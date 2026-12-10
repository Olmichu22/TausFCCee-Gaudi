// F5 gate (regression): fit of the original closed-WP BINED file, against the values of the
// original fitPolAssym.py on the same file (validation/reports/F5_fit_numbers.md).
// Skipped (exit 77) when the file is not accessible.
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
  std::printf("%s\n", fail ? "FAIL" : "PASS");
  return fail ? 1 : 0;
}
