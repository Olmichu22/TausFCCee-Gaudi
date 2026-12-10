#pragma once
// Fit steps F5-F8 (design doc §3): pseudo-data, per-cos(theta)-bin template fit of P_tau and
// fit of P(cos theta) -> A_tau, A_e, sin^2 theta_eff. Port of fitPolAssym.py.
//
// The production fit uses TMinuit with the same parameters, steps, limits and error
// definition as the original, so that the results agree to the printed digits.
#include <optional>
#include <string>
#include <vector>

namespace tautool::pol {

enum class BgMode { None, Total, Mig, Ext, Split };
BgMode bgModeFromString(const std::string& s);
std::string bgModeTag(BgMode m);  // "_def", "_def_split", ... as fitPolAssym.fit_tag

/// Templates of one cos(theta) bin (or the full range), after rebin. Index 0 is the underflow
/// and n+1 the overflow, as TH1; the fit uses bins 1..n+1 (overflow included, as the original).
struct BinTemplates {
  double cosMin = -1, cosMax = 1;
  std::vector<double> signal, ptauP1, ptauM1, bgTotal, bgMig, bgExt;  // bgExt = sum of externals
  std::vector<double> data;
};

struct BinnedInput {
  std::vector<BinTemplates> bins;  // per cos(theta) bin
  BinTemplates full;               // full range
  double nSignal = 0, nMig = 0;
  std::vector<std::pair<std::string, double>> nExternal;  // integrals of the full range
};


struct FitOptions {
  BgMode bgMode = BgMode::Total;
  bool likelihood = true;              // Poisson deviance; false: chi2
  std::optional<unsigned> toySeed;     // Poisson toy of the pseudo-data (not bit-equal to numpy)
  std::optional<std::string> dataInput;  // BINED with the pseudo-data (systematic variation)
  bool quiet = true;
};

struct BinFitResult {
  double scaleSignal = 0, scaleSignalErr = 0;
  double pol = 0, polErr = 0;
  double scaleBg = 0, scaleBgErr = 0;        // total / mig / ext
  double scaleBgMig = 0, scaleBgMigErr = 0;  // split
  double scaleBgExt = 0, scaleBgExtErr = 0;  // split
  int status = 0;
};

struct AsymmetryResult {
  double aTau = 0, aTauErr = 0, aE = 0, aEErr = 0;
  double gvga = 0, gvgaErr = 0, sin2eff = 0, sin2effErr = 0;
};

struct FitResult {
  std::vector<BinFitResult> bins;
  BinFitResult full;
  AsymmetryResult asym;
};

/// Reads a BINED file (makeCosBins / writeBined format) and builds the pseudo-data for opt:
/// the sum of the templates of opt.bgMode (Asimov) or, with opt.dataInput, the same components
/// read from another BINED. Then applies the Poisson toy if opt.toySeed is set.
BinnedInput readBined(const std::string& path, const FitOptions& opt, int nBins = 20, int rebin = 2);

/// Per-bin fit with TMinuit (fitPolAssym.dofit).
BinFitResult fitBin(const BinTemplates& t, const FitOptions& opt);

/// chi2 fit of P(cos theta) with TMinuit -> A_tau, A_e (fitPolAssym.my_minimization2).
AsymmetryResult fitAsymmetry(const std::vector<double>& centres, const std::vector<double>& pol,
                             const std::vector<double>& polErr, bool quiet = true);

/// Full fit: every bin, the full range and the asymmetry.
FitResult runFit(const BinnedInput& in, const FitOptions& opt);

/// Writes asymmetry_results<tag>.txt, fit_parameters_per_bin<tag>.txt and event_counts<tag>.txt
/// with the same format as fitPolAssym.
void writeFitResults(const std::string& outdir, const BinnedInput& in, const FitResult& r, const FitOptions& opt);

} // namespace tautool::pol
