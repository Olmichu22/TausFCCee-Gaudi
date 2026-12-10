#pragma once
// Fast fit used by the optimiser: port of RhoAnalysis/scripts_bhabha_cutopt/fastfit.py.
// Same model as the production fit (Poisson deviance per cos(theta) bin, then P(cos theta)),
// minimised with a few Newton steps and with analytic errors; it also propagates the MC
// statistics of the external backgrounds to P and A_tau.
#include <limits>
#include <string>
#include <vector>

namespace tautool::pol::fast {

inline constexpr double kInf = std::numeric_limits<double>::infinity();
inline constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

inline constexpr double kATauRef = 0.1472;  // point of the A_tau / A_e Jacobian
inline constexpr double kAERef = 0.1470;

/// (nCos x nX) template, row-major: h[c * nX + x].
struct Hist2 {
  int nCos = 0, nX = 0;
  std::vector<double> v;
  Hist2() = default;
  Hist2(int c, int x) : nCos(c), nX(x), v(static_cast<std::size_t>(c) * x, 0.0) {}
  double& at(int c, int x) { return v[static_cast<std::size_t>(c) * nX + x]; }
  double at(int c, int x) const { return v[static_cast<std::size_t>(c) * nX + x]; }
  std::vector<double> row(int c) const { return {v.begin() + c * nX, v.begin() + (c + 1) * nX}; }
  std::vector<double> sumCos() const;  // sum over cos(theta) bins
  Hist2& operator+=(const Hist2& o);
};

struct External {
  std::string name;
  std::vector<double> t;  // weighted content, same binning as the fitted histogram
  double w = 0;           // per-event weight
};

struct BinFit {
  double pol = 0;
  double sigma = 0;
  std::vector<double> varMc;  // one entry per external component
};

/// Poisson template fit of one bin (fastfit.bin_fit). split: separate scales for migrations
/// (bg - sum ext) and for the sum of the externals.
BinFit binFit(std::vector<double> n, std::vector<double> p1, std::vector<double> m1, std::vector<double> bg,
              std::vector<External> ext, bool split, int nIter = 10);

struct AsymFit {
  double aTau = kNaN, aE = kNaN;
  double sigmaATau = kInf, sigmaAE = kInf, mcATau = kInf, mcAE = kInf;
};
/// chi2 fit of P(cos theta) with errors from the Jacobian at the reference point (fastfit.asym_fit).
AsymFit asymFit(const std::vector<double>& centres, const std::vector<double>& pol, const std::vector<double>& sig,
                const std::vector<double>* varMc);

struct ExtTemplate {
  std::string name;
  Hist2 t;
  double w = 0;
};

struct Result {
  double sigmaPfull = kInf, pFull = 0, mcPfull = 0;
  AsymFit asym;
  std::vector<double> mcATauByComponent, mcAEByComponent;
};
/// Sums groups of `rebin` X bins (fastfit.rebin_x).
Hist2 rebinX(const Hist2& h, int rebin);

/// fastfit.fit_all: data defaults to SM + BG (Asimov).
Result fitAll(Hist2 sm, Hist2 p1, Hist2 m1, Hist2 bg, std::vector<ExtTemplate> ext, bool fullOnly, bool split,
              int rebin = 2, const Hist2* data = nullptr);

} // namespace tautool::pol::fast
