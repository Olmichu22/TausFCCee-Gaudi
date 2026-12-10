// polOptimize: cut optimisation of a CutSet with free cuts (port of cutopt.py).
//
// Optimisation (two SA levels as cutopt.main: sigma(P) inclusive, then sigma(A_tau)):
//   polOptimize --samples S.yaml --cutset C.yaml -o outdir [--objective fit|fit+mc]
//               [--mc-scale k] [--bg-mode total|split] [--seed s] [--n-chains 12]
//               [--iters1 200] [--iters2 150] [--threads N]
// writes outdir/result_<tag>.json (best point, summaries, histories) and
// outdir/WP_<tag>.yaml (the frozen CutSet).
//
// Evaluation of fixed points (validation):
//   polOptimize --samples S.yaml --cutset C.yaml --eval points.txt [--bg-mode split] -o out.json
// points.txt: one point per line, "label x_0 ... x_{n-1}" in the parameter order of the CutSet.
//
// Differentiable variant (design doc §2.1):
//   --method gradient   AnnealedAdam on the soft objective (sigma(A_tau), objective fit only)
//   --soft-check points.txt -o report.txt
//                       soft vs hard objective for decreasing softness, and the AutoDiff
//                       gradient vs central finite differences.
#include "k4TauAnalysis/pol/Optimize.h"
#include "k4TauAnalysis/pol/SelectedSample.h"
#include "k4TauAnalysis/pol/SoftFit.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace tautool::pol;
using namespace tautool::pol::opt;

namespace {
std::string num(double v) {
  if (!std::isfinite(v)) {
    return "null";
  }
  char b[64];
  std::snprintf(b, sizeof b, "%.17g", v);
  return b;
}

std::string vec(const std::vector<double>& v) {
  std::string s = "[";
  for (std::size_t k = 0; k < v.size(); ++k) {
    s += (k ? ", " : "") + num(v[k]);
  }
  return s + "]";
}

std::string evalJson(const Evaluation& e) {
  std::ostringstream os;
  const auto& f = e.fit;
  os << "{\"sigma_Atau\": " << num(f.asym.sigmaATau) << ", \"sigma_Ae\": " << num(f.asym.sigmaAE)
     << ", \"mc_Atau\": " << num(f.asym.mcATau) << ", \"mc_Ae\": " << num(f.asym.mcAE)
     << ", \"sigma_Pfull\": " << num(f.sigmaPfull) << ", \"mc_Pfull\": " << num(f.mcPfull) << ", \"Atau\": " << num(f.asym.aTau)
     << ", \"Ae\": " << num(f.asym.aE) << ", \"n_sig\": " << num(e.nSig) << ", \"n_mig\": " << num(e.nMig);
  for (std::size_t k = 0; k < e.extNames.size(); ++k) {
    os << ", \"n_" << e.extNames[k] << "\": " << num(e.nExt[k]) << ", \"n_" << e.extNames[k] << "_raw\": " << num(e.nExtRaw[k]);
    if (k < f.mcATauByComponent.size()) {
      os << ", \"mc_Atau_" << e.extNames[k] << "\": " << num(f.mcATauByComponent[k]);
    }
  }
  os << "}";
  return os.str();
}

std::string summaryJson(const SelectedSample& s, const Params& x, bool split) {
  std::string out = "{";
  for (Half h : {Half::Train, Half::Test, Half::All}) {
    out += std::string(h == Half::Train ? "" : ", ") + "\"" + halfName(h) + "\": " + evalJson(s.evaluate(x, h, false, split));
  }
  return out + "}";
}

std::string historyJson(const std::vector<double>& h) { return vec(h); }
} // namespace

int main(int argc, char** argv) {
  std::string samplesPath, cutsetPath, out, evalPath, softCheckPath, method = "sa", objective = "fit";
  double mcScale = 1.0;
  bool split = false;
  unsigned long seed = 1;
  int nChains = 12, iters1 = 200, iters2 = 150, nThreads = 12;
  long maxEntries = -1;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "--samples") {
      samplesPath = next();
    } else if (a == "--cutset") {
      cutsetPath = next();
    } else if (a == "-o") {
      out = next();
    } else if (a == "--eval") {
      evalPath = next();
    } else if (a == "--soft-check") {
      softCheckPath = next();
    } else if (a == "--method") {
      method = next();
    } else if (a == "--objective") {
      objective = next();
    } else if (a == "--mc-scale") {
      mcScale = std::stod(next());
    } else if (a == "--bg-mode") {
      split = next() == "split";
    } else if (a == "--seed") {
      seed = std::stoul(next());
    } else if (a == "--n-chains") {
      nChains = std::stoi(next());
    } else if (a == "--iters1") {
      iters1 = std::stoi(next());
    } else if (a == "--iters2") {
      iters2 = std::stoi(next());
    } else if (a == "--threads") {
      nThreads = std::stoi(next());
    } else if (a == "--max-entries") {
      maxEntries = std::stol(next());
    } else {
      std::cerr << "unknown option " << a << "\n";
      return 2;
    }
  }
  if (samplesPath.empty() || cutsetPath.empty() || out.empty() || (objective != "fit" && objective != "fit+mc")) {
    std::cerr << "usage: polOptimize --samples S.yaml --cutset C.yaml -o OUT [--eval points.txt] [--objective fit|fit+mc] "
                 "[--mc-scale k] [--bg-mode total|split] [--seed s] [--n-chains n] [--iters1 n] [--iters2 n] [--threads n]\n";
    return 2;
  }
  const auto t0 = std::chrono::steady_clock::now();
  auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
  const SamplesConfig samples = SamplesConfig::fromYaml(samplesPath);
  const CutSet cs = CutSet::fromYaml(cutsetPath);
  std::cout << cs.describe();
  const SelectedSample sample(samples, cs, nThreads, 50, 20, maxEntries);
  const ParamSpace space = ParamSpace::fromCutSet(cs);
  std::printf("[polOptimize] %zu events depend on the cuts, %zu in fixed channels, %zu parameters (%.1f s)\n", sample.size(),
              sample.sizeFixed(), space.dim(), elapsed());

  // ── evaluation of fixed points ──
  if (!evalPath.empty()) {
    std::ifstream in(evalPath);
    std::ofstream os(out);
    os << "{";
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
      std::istringstream ls(line);
      std::string label;
      if (!(ls >> label) || label[0] == '#') {
        continue;
      }
      Params x;
      for (double v; ls >> v;) {
        x.push_back(v);
      }
      os << (first ? "" : ",\n") << "\"" << label << "\": " << summaryJson(sample, x, split);
      first = false;
    }
    os << "}\n";
    std::printf("[polOptimize] evaluations written to %s (%.1f s)\n", out.c_str(), elapsed());
    return 0;
  }

  auto readPoints = [](const std::string& path) {
    std::vector<std::pair<std::string, Params>> pts;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream ls(line);
      std::string label;
      if (!(ls >> label) || label[0] == '#') {
        continue;
      }
      Params x;
      for (double v; ls >> v;) {
        x.push_back(v);
      }
      pts.emplace_back(label, x);
    }
    return pts;
  };

  // ── soft objective checks (F7 gates a, b) ──
  if (!softCheckPath.empty()) {
    FILE* f = std::fopen(out.c_str(), "w");
    const std::vector<double> taus{1e-2, 1e-3, 1e-4, 1e-6};
    for (const auto& [label, x] : readPoints(softCheckPath)) {
      const Evaluation h = sample.evaluate(x, Half::Train, false, split);
      std::fprintf(f, "point %s hard %.12g", label.c_str(), h.fit.asym.sigmaATau);
      for (double tau : taus) {
        std::fprintf(f, " soft%.0e %.12g", tau, soft::fitError(sample.softTemplates(x, tau, Half::Train), 2, split, nullptr));
      }
      std::fprintf(f, "\n");
      // gradient at softness 0.01: AutoDiff vs central differences
      const double tau = 1e-2;
      Params g;
      soft::fitError(sample.softTemplates(x, tau, Half::Train), 2, split, &g);
      for (std::size_t d = 0; d < x.size(); ++d) {
        const double hstep = 1e-5 * (space.hi[d] - space.lo[d]);
        Params xp = x, xm = x;
        xp[d] += hstep;
        xm[d] -= hstep;
        const double fd = (soft::fitError(sample.softTemplates(xp, tau, Half::Train), 2, split, nullptr) -
                           soft::fitError(sample.softTemplates(xm, tau, Half::Train), 2, split, nullptr)) /
                          (2 * hstep);
        std::fprintf(f, "grad %s %s %.10g %.10g\n", label.c_str(), space.names[d].c_str(), g[d], fd);
      }
      std::fflush(f);
    }
    std::fclose(f);
    std::printf("[polOptimize] soft checks written to %s (%.1f s)\n", out.c_str(), elapsed());
    return 0;
  }

  // ── two-level optimisation (cutopt.main) ──
  Params xInit, xLoose;
  for (const auto& p : cs.parameters()) {
    xInit.push_back(p.value);
  }
  for (const auto& p : cs.loosened().parameters()) {
    xLoose.push_back(p.value);
  }
  const bool mc = objective == "fit+mc";
  const double k = mc ? mcScale : 0.0;
  const Evaluation ref = sample.evaluate(xInit, Half::Train, false, split);
  const double norm1 = std::hypot(ref.fit.sigmaPfull, k * ref.fit.mcPfull);
  const double norm2 = std::hypot(ref.fit.asym.sigmaATau, k * ref.fit.asym.mcATau);
  std::printf("[polOptimize] reference (initial values, train): %s\n", evalJson(ref).c_str());

  std::string tag = mc ? "fit_mc" : "fit";
  if (mc && mcScale != 1.0) {
    char b[32];
    std::snprintf(b, sizeof b, "fit_mc%g", mcScale);
    tag = b;
  }
  tag += "_s" + std::to_string(seed);
  if (split) {
    tag = "split_" + tag;
  }

  if (method == "gradient") {
    if (mc) {
      std::cerr << "--method gradient supports only --objective fit\n";
      return 2;
    }
    FitObjectiveConfig og{2, false, 1.0, split, Half::Train, norm2};
    soft::SoftFitObjective sf(sample, og, 0.05);
    AdamConfig ac;
    ac.verbose = true;
    std::vector<Params> seeds{xInit, xLoose};
    for (const auto& [label, x] : (evalPath.empty() ? std::vector<std::pair<std::string, Params>>{} : readPoints(evalPath))) {
      seeds.push_back(x);
    }
    const OptResult rg = AnnealedAdam(ac).minimize(sf, space, seeds);
    const FitObjective hard(sample, og);
    const double fHard = hard.value(rg.bestX);
    std::printf("[polOptimize] gradient done: soft f %.5f, hard f %.5f (%.1f s, %d gradient evaluations)\n", rg.bestF, fHard,
                elapsed(), rg.nEvaluations);
    std::filesystem::create_directories(out);
    const std::string gtag = std::string(split ? "split_" : "") + "gradient";
    CutSet wp = cs;
    wp.setParameters(rg.bestX);
    std::ofstream(out + "/WP_" + gtag + ".yaml") << "# Frozen WP from polOptimize --method gradient on " << cutsetPath << "\n"
                                                  << wp.toYaml();
    std::ofstream js(out + "/result_" + gtag + ".json");
    js << "{\n\"method\": \"gradient\", \"bg_mode\": \"" << (split ? "split" : "total") << "\",\n\"best_x\": " << vec(rg.bestX)
       << ", \"best_f_soft\": " << num(rg.bestF) << ", \"best_f\": " << num(fHard) << ",\n\"best\": " << summaryJson(sample, rg.bestX, split)
       << ",\n\"history\": " << historyJson(rg.historyBest) << ",\n\"n_evaluations\": " << rg.nEvaluations
       << ", \"seconds\": " << num(elapsed()) << "\n}\n";
    return 0;
  }

  SAConfig c1;
  c1.nChains = nChains;
  c1.nIters = iters1;
  c1.tMax = 0.05;
  c1.tMin = 0.002;
  c1.cooling = 0.985;
  c1.stepFrac = 0.08;
  c1.stepMax = 0.4;
  c1.patience = 80;
  c1.seed = seed;
  c1.nThreads = nThreads;
  c1.verbose = true;
  FitObjectiveConfig o1{1, mc, mcScale, split, Half::Train, norm1};
  OptResult r1;
  if (iters1 > 0) {
    r1 = ParallelTemperingSA(c1).minimize(FitObjective(sample, o1), space, {xInit, xLoose});
    std::printf("[polOptimize] level 1 done: best %.5f (%.1f s)\n", r1.bestF, elapsed());
  } else {
    r1.bestX = xInit;
    r1.bestF = FitObjective(sample, o1).value(xInit);
  }
  SAConfig c2 = c1;
  c2.nIters = iters2;
  c2.tMax = 0.01;
  c2.tMin = 0.0005;
  c2.cooling = 0.98;
  c2.stepFrac = 0.03;
  c2.stepMax = 0.15;
  c2.patience = 60;
  c2.seed = seed + 1000;
  FitObjectiveConfig o2{2, mc, mcScale, split, Half::Train, norm2};
  const OptResult r2 = ParallelTemperingSA(c2).minimize(FitObjective(sample, o2), space, {r1.bestX, xInit});
  std::printf("[polOptimize] level 2 done: best %.5f (%.1f s)\n", r2.bestF, elapsed());

  std::filesystem::create_directories(out);
  CutSet wp = cs;
  wp.setParameters(r2.bestX);
  {
    std::ofstream y(out + "/WP_" + tag + ".yaml");
    y << "# Frozen WP from polOptimize (" << objective << ", mc_scale " << mcScale << ", bg " << (split ? "split" : "total")
      << ", seed " << seed << ") on " << cutsetPath << "\n";
    y << wp.toYaml();
  }
  std::ofstream js(out + "/result_" + tag + ".json");
  js << "{\n\"objective\": \"" << objective << "\", \"bg_mode\": \"" << (split ? "split" : "total") << "\", \"mc_scale\": " << num(mcScale)
     << ", \"seed\": " << seed << ",\n\"cutset\": \"" << cutsetPath << "\", \"samples\": \"" << samplesPath << "\",\n\"names\": [";
  for (std::size_t d = 0; d < space.dim(); ++d) {
    js << (d ? ", " : "") << "\"" << space.names[d] << "\"";
  }
  js << "],\n\"bounds\": [";
  for (std::size_t d = 0; d < space.dim(); ++d) {
    js << (d ? ", " : "") << "[" << num(space.lo[d]) << ", " << num(space.hi[d]) << "]";
  }
  js << "],\n\"best_x_level1\": " << vec(r1.bestX) << ", \"best_f_level1\": " << num(r1.bestF) << ",\n\"best_x\": " << vec(r2.bestX)
     << ", \"best_f\": " << num(r2.bestF) << ",\n\"best\": " << summaryJson(sample, r2.bestX, split)
     << ",\n\"best_level1\": " << summaryJson(sample, r1.bestX, split) << ",\n\"reference\": {\"initial\": "
     << summaryJson(sample, xInit, split) << ", \"loosened\": " << summaryJson(sample, xLoose, split)
     << "},\n\"x_initial\": " << vec(xInit) << ", \"x_loosened\": " << vec(xLoose) << ",\n\"history1\": " << historyJson(r1.historyBest)
     << ",\n\"history2\": " << historyJson(r2.historyBest) << ",\n\"n_evaluations\": " << (r1.nEvaluations + r2.nEvaluations)
     << ", \"seconds\": " << num(elapsed()) << "\n}\n";
  std::printf("[polOptimize] %s/result_%s.json and WP_%s.yaml written (%.1f s)\n", out.c_str(), tag.c_str(), tag.c_str(), elapsed());
  return 0;
}
