// F5 gate (regression): fit of the original closed-WP BINED file, against the values of the
// original fitPolAssym.py on the same file (validation/reports/F5_fit_numbers.md).
// Skipped (exit 77) when the file is not accessible.
#include "k4TauAnalysis/pol/FastFit.h"
#include "k4TauAnalysis/pol/Fit.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>

using namespace tautool::pol;

int main(int argc, char** argv) {
  const std::string path = argc > 1 ? argv[1] : "";
  if (path.empty() || !std::filesystem::exists(path)) {
    std::printf("BINED file not accessible (skipped)\n");
    return 77;
  }
  int fail = 0;
  auto check = [&](const char* name, double got, double ref, double tol) {
    const double d = std::abs(got - ref) / std::abs(ref);
    std::printf("%-16s %.10f  ref %.10f  rel %.1e\n", name, got, ref, d);
    fail += d > tol;
  };
  constexpr double r_atau_err_total = 0.0026151872, r_ae_err_total = 0.0034892881;
  for (const char* mode : {"total", "split"}) {
    FitOptions opt;
    opt.bgMode = bgModeFromString(mode);
    const FitResult r = runFit(readBined(path, opt), opt);
    const bool total = std::string(mode) == "total";
    std::printf("== %s\n", mode);
    check("Atau", r.asym.aTau, total ? 0.1472126931 : 0.1472077593, 1e-8);
    check("Atau_err", r.asym.aTauErr, total ? 0.0026151872 : 0.0026631692, 1e-7);
    check("Ae", r.asym.aE, total ? 0.1469656750 : 0.1469670058, 1e-8);
    check("Ae_err", r.asym.aEErr, total ? 0.0034892881 : 0.0035531756, 1e-7);
  }
  // Fast fit (optimiser) against the production fit on the same templates: errors < 0.1 %
  {
    FitOptions opt;
    const BinnedInput in = readBined(path, opt);
    const FitResult prod = runFit(in, opt);
    const int nC = static_cast<int>(in.bins.size()), nX = static_cast<int>(in.bins[0].signal.size()) - 2;
    fast::Hist2 sm(nC, nX), p1(nC, nX), m1(nC, nX), bg(nC, nX);
    for (int c = 0; c < nC; ++c) {
      for (int x = 0; x < nX; ++x) {  // TH1 bins 1..nX: no under/overflow
        sm.at(c, x) = in.bins[c].signal[x + 1];
        p1.at(c, x) = in.bins[c].ptauP1[x + 1];
        m1.at(c, x) = in.bins[c].ptauM1[x + 1];
        bg.at(c, x) = in.bins[c].bgTotal[x + 1];
      }
    }
    const fast::Result f = fast::fitAll(sm, p1, m1, bg, {}, false, false, 1);
    std::printf("== fast fit vs production (total)\n");
    check("sigma_Atau", f.asym.sigmaATau, r_atau_err_total, 1e-3);
    check("sigma_Ae", f.asym.sigmaAE, r_ae_err_total, 1e-3);
    check("sigma_Pfull", f.sigmaPfull, prod.full.polErr, 1e-3);
    check("Atau", f.asym.aTau, prod.asym.aTau, 1e-3);
  }
  std::printf("%s\n", fail ? "FAIL" : "PASS");
  return fail ? 1 : 0;
}
