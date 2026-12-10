#pragma once
// Differentiable variant of the optimisation objective (design doc §2.1, phase F7).
//
// The templates come from SelectedSample::softTemplates (sigmoid cuts, analytic gradient in
// x). The fast fit of FastFit.cpp is written once, templated on the scalar type, and run with
// Eigen::AutoDiffScalar to carry the gradient through the per-bin Newton iterations, the
// Hessian inverse and the P(cos theta) fit. With soft width -> 0 it is the hard objective.
// The MC-statistics term is not included (objective "fit").
#include "k4TauAnalysis/pol/Optimize.h"
#include "k4TauAnalysis/pol/SelectedSample.h"

#include <vector>

namespace tautool::pol::soft {

/// sigma(A_tau) (level 2) or sigma(P) of the full range (level 1) of the fast fit on soft
/// templates; fills grad (d/dx) when it is not null. Returns +inf when the fit fails.
double fitError(const SoftTemplates& t, int level, bool split, std::vector<double>* grad);

/// Objective with gradient; the softness can be changed between optimisation stages.
class SoftFitObjective : public opt::ISmoothedObjective {
public:
  SoftFitObjective(const SelectedSample& s, opt::FitObjectiveConfig cfg, double tauRel)
      : m_s(s), m_cfg(cfg), m_tau(tauRel) {}
  double value(const opt::Params& x) const override;
  bool hasGradient() const override { return true; }
  double valueAndGradient(const opt::Params& x, opt::Params& grad) const override;
  void setSoftness(double tauRel) override { m_tau = tauRel; }
  double softness() const { return m_tau; }

private:
  const SelectedSample& m_s;
  opt::FitObjectiveConfig m_cfg;
  double m_tau;
};

} // namespace tautool::pol::soft
