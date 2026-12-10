// polFit: polarisation fit of a BINED file (port of fitPolAssym.py, numerical part).
//
//   polFit -i BINED.root -o outdir [--bg-mode total|split|mig|ext|none] [--chi2]
//          [--nBins 20] [--rebin 2] [--data BINED_variation.root] [--toys N --seed S]
#include "k4TauAnalysis/pol/Fit.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

using namespace tautool::pol;

int main(int argc, char** argv) {
  std::string input, outdir = ".";
  FitOptions opt;
  int nBins = 20, rebin = 2, nToys = 0;
  unsigned seed = 1;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "-i") {
      input = next();
    } else if (a == "-o") {
      outdir = next();
    } else if (a == "--bg-mode") {
      opt.bgMode = bgModeFromString(next());
    } else if (a == "--chi2") {
      opt.likelihood = false;
    } else if (a == "--nBins") {
      nBins = std::stoi(next());
    } else if (a == "--rebin") {
      rebin = std::stoi(next());
    } else if (a == "--data") {
      opt.dataInput = next();
    } else if (a == "--toys") {
      nToys = std::stoi(next());
    } else if (a == "--seed") {
      seed = static_cast<unsigned>(std::stoul(next()));
    } else if (a == "-v") {
      opt.quiet = false;
    } else {
      std::cerr << "unknown option " << a << "\n";
      return 2;
    }
  }
  if (input.empty()) {
    std::cerr << "usage: polFit -i BINED.root -o outdir [--bg-mode total|split|mig|ext|none] [--chi2] "
                 "[--nBins N] [--rebin N] [--data BINED.root] [--toys N --seed S] [-v]\n";
    return 2;
  }
  const BinnedInput in = readBined(input, opt, nBins, rebin);
  const FitResult r = runFit(in, opt);
  writeFitResults(outdir, in, r, opt);
  std::printf("Atau  %.6f +- %.6f\nAe    %.6f +- %.6f\nsin2  %.6f +- %.6f\n", r.asym.aTau, r.asym.aTauErr, r.asym.aE,
              r.asym.aEErr, r.asym.sin2eff, r.asym.sin2effErr);
  if (nToys > 0) {
    // Pulls of A_tau and A_e with respect to the Asimov result
    FILE* f = std::fopen((outdir + "/toys" + bgModeTag(opt.bgMode) + ".txt").c_str(), "w");
    std::fprintf(f, "# toy Atau Atau_err Ae Ae_err\n");
    double s1 = 0, s2 = 0, e1 = 0, e2 = 0;
    for (int k = 0; k < nToys; ++k) {
      FitOptions to = opt;
      to.toySeed = seed + static_cast<unsigned>(k);
      const FitResult t = runFit(readBined(input, to, nBins, rebin), to);
      std::fprintf(f, "%d %.8f %.8f %.8f %.8f\n", k, t.asym.aTau, t.asym.aTauErr, t.asym.aE, t.asym.aEErr);
      const double pt = (t.asym.aTau - r.asym.aTau) / t.asym.aTauErr, pe = (t.asym.aE - r.asym.aE) / t.asym.aEErr;
      s1 += pt;
      s2 += pt * pt;
      e1 += pe;
      e2 += pe * pe;
    }
    std::fclose(f);
    const double mt = s1 / nToys, me = e1 / nToys;
    std::printf("toys %d: pull Atau mean %.3f width %.3f | pull Ae mean %.3f width %.3f\n", nToys, mt,
                std::sqrt(s2 / nToys - mt * mt), me, std::sqrt(e2 / nToys - me * me));
  }
  return 0;
}
