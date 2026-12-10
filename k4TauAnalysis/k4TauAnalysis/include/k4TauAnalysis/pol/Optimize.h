#pragma once
// Cut optimisation (design doc §2): parameter space, interchangeable objectives and
// optimisers. The default optimiser is the parallel-tempering SA of
// pso_calibration/sa.py; the default objective is the error of the fast fit (cutopt.py).
#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/SelectedSample.h"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace tautool::pol::opt {

using Params = std::vector<double>;

struct ParamSpace {
  std::vector<std::string> names;
  std::vector<double> lo, hi;
  std::vector<CutSet::Constraint> constraints;  // x[iMin] < x[iMax] - gap

  std::size_t dim() const { return names.size(); }
  bool feasible(const Params& x) const;
  static ParamSpace fromCutSet(const CutSet& cs);
};

class IObjective {
public:
  virtual ~IObjective() = default;
  /// Must be thread-safe: optimisers evaluate several points at once.
  virtual double value(const Params& x) const = 0;
  virtual bool hasGradient() const { return false; }
  virtual double valueAndGradient(const Params& x, Params& grad) const;
};

/// Objective from a plain function (tests).
class FunctionObjective : public IObjective {
public:
  explicit FunctionObjective(std::function<double(const Params&)> f) : m_f(std::move(f)) {}
  double value(const Params& x) const override { return m_f(x); }

private:
  std::function<double(const Params&)> m_f;
};

struct OptResult {
  Params bestX;
  double bestF = 0;
  std::vector<double> historyBest;
  std::vector<std::vector<double>> energies, temperatures, stepSizes;  // per iteration, chain 0 coldest
  int nEvaluations = 0;
};

class IOptimizer {
public:
  virtual ~IOptimizer() = default;
  virtual bool needsGradient() const = 0;
  virtual OptResult minimize(const IObjective& f, const ParamSpace& space, const std::vector<Params>& seeds) = 0;
};

/// Same fields and defaults as pso_calibration.sa.SAConfig (njobs -> nThreads).
struct SAConfig {
  int nChains = 10;
  int nIters = 150;
  double tMax = 0.02;
  double tMin = 0.001;
  double cooling = 0.97;
  double tMaxFinal = -1;  // < 0: 2 * tMin
  double stepFrac = 0.03;
  double stepMin = 0.002;
  double stepMax = 0.30;
  double targetAccept = 0.35;
  int adaptEvery = 5;
  double adaptGain = 1.0;
  int swapEvery = 1;
  int maxResample = 50;
  std::uint64_t seed = 123;
  int patience = 40;
  double tol = 1e-6;
  int nThreads = 8;
  bool verbose = false;
};

/// Parallel-tempering simulated annealing (port of pso_calibration.sa.sa_minimize). Same
/// algorithm; not bit-reproducible with the original (different random generator).
class ParallelTemperingSA : public IOptimizer {
public:
  explicit ParallelTemperingSA(SAConfig cfg) : m_cfg(cfg) {}
  bool needsGradient() const override { return false; }
  OptResult minimize(const IObjective& f, const ParamSpace& space, const std::vector<Params>& seeds) override;

private:
  SAConfig m_cfg;
};

/// Objective whose smoothing can be changed between stages (soft cuts, design doc §2.1).
class ISmoothedObjective : public IObjective {
public:
  virtual void setSoftness(double tauRel) = 0;
};

struct AdamConfig {
  std::vector<double> softness{0.05, 0.02, 0.01, 0.005, 0.002};  // tau schedule (relative)
  int itersPerStage = 60;
  double lr = 0.01;  // in unit coordinates of the parameter box
  double beta1 = 0.9, beta2 = 0.999, eps = 1e-8;
  bool verbose = false;
};

/// Gradient descent (Adam) in the unit box, projected onto the bounds and the constraints,
/// with the softness of the objective reduced stage by stage. Runs from every seed and
/// returns the best end point (value at the last softness).
class AnnealedAdam : public IOptimizer {
public:
  explicit AnnealedAdam(AdamConfig cfg) : m_cfg(std::move(cfg)) {}
  bool needsGradient() const override { return true; }
  OptResult minimize(const IObjective& f, const ParamSpace& space, const std::vector<Params>& seeds) override;

private:
  AdamConfig m_cfg;
};

/// Projection onto the bounds and the constraints x[iMin] < x[iMax] - gap.
Params project(const ParamSpace& space, Params x);

// ── Objectives on a SelectedSample (cutopt.Objective) ────────────────────────
struct FitObjectiveConfig {
  int level = 2;           // 1: sigma(P) of the full range; 2: sigma(A_tau)
  bool withMc = false;     // "fit+mc": add mcScale * sigma_MC(backgrounds) in quadrature
  double mcScale = 1.0;
  bool split = false;      // fast fit with the split background model
  Half half = Half::Train;
  double norm = 1.0;       // value at the reference point (the objective is relative)
};

class FitObjective : public IObjective {
public:
  FitObjective(const SelectedSample& s, FitObjectiveConfig cfg) : m_s(s), m_cfg(cfg) {}
  double value(const Params& x) const override;
  /// Unnormalised error for an evaluation (sigma, or sigma (+) mcScale * mc).
  static double error(const Evaluation& e, const FitObjectiveConfig& cfg);

private:
  const SelectedSample& m_s;
  FitObjectiveConfig m_cfg;
};

/// Runs f on every point with nThreads threads.
std::vector<double> evaluateBatch(const IObjective& f, const std::vector<Params>& xs, int nThreads);

} // namespace tautool::pol::opt
