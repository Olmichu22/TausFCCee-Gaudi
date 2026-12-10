// F6 gate (b): the parallel-tempering SA on test functions with a known minimum, and the
// CutSet parameter machinery (parameters, constraints, loosened, toYaml round trip).
#include "k4TauAnalysis/pol/Optimize.h"

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <cstdio>
#include <atomic>
#include <numbers>
#include <string>

using namespace tautool::pol;
using namespace tautool::pol::opt;

namespace {
int fail = 0;
void check(bool ok, const char* what) {
  std::printf("%-60s %s\n", what, ok ? "ok" : "FAIL");
  fail += !ok;
}
} // namespace

// --bench N: final f of N seeds on both functions with fixed configurations, to compare with
// pso_calibration.sa (validation/compare/compare_sa.py).
int bench(int n) {
  ParamSpace ra;
  for (int d = 0; d < 3; ++d) {
    ra.names.push_back("x" + std::to_string(d));
    ra.lo.push_back(-5.12);
    ra.hi.push_back(5.12);
  }
  FunctionObjective fr([](const Params& x) {
    double v = 10.0 * x.size();
    for (double xi : x) {
      v += xi * xi - 10 * std::cos(2 * std::numbers::pi * xi);
    }
    return v;
  });
  ParamSpace ro;
  for (int d = 0; d < 4; ++d) {
    ro.names.push_back("x" + std::to_string(d));
    ro.lo.push_back(-2);
    ro.hi.push_back(2);
  }
  ro.constraints = {{0, 1, -0.5}, {2, 3, -0.5}};
  FunctionObjective fo([](const Params& x) {
    double v = 0;
    for (std::size_t d = 0; d + 1 < x.size(); ++d) {
      v += 100 * std::pow(x[d + 1] - x[d] * x[d], 2) + std::pow(1 - x[d], 2);
    }
    return v;
  });
  SAConfig c;  // the defaults of sa.SAConfig, 12 chains, 300 iterations, wider ladder
  c.nChains = 12;
  c.nIters = 300;
  c.tMax = 5;
  c.tMin = 0.01;
  c.cooling = 0.98;
  c.nThreads = 1;
  for (int k = 1; k <= n; ++k) {
    c.seed = static_cast<std::uint64_t>(k);
    const OptResult a = ParallelTemperingSA(c).minimize(fr, ra, {});
    const OptResult b = ParallelTemperingSA(c).minimize(fo, ro, {{-1.5, -1.0, 0.0, 0.0}});
    std::printf("%d %.10g %d %.10g %d\n", k, a.bestF, a.nEvaluations, b.bestF, b.nEvaluations);
  }
  return 0;
}

int main(int argc, char** argv) {
  if (argc > 2 && std::string(argv[1]) == "--bench") {
    return bench(std::stoi(argv[2]));
  }
  // ── Rastrigin 3D on [-5.12, 5.12]: global minimum 0 at the origin, many local minima ──
  {
    ParamSpace s;
    for (int d = 0; d < 3; ++d) {
      s.names.push_back("x" + std::to_string(d));
      s.lo.push_back(-5.12);
      s.hi.push_back(5.12);
    }
    FunctionObjective f([](const Params& x) {
      double v = 10.0 * x.size();
      for (double xi : x) {
        v += xi * xi - 10 * std::cos(2 * std::numbers::pi * xi);
      }
      return v;
    });
    SAConfig c;
    c.nChains = 12;
    c.nIters = 4000;
    c.tMax = 20;
    c.tMin = 0.005;
    c.cooling = 0.998;
    c.stepFrac = 0.05;
    c.patience = 4000;
    c.tol = 1e-9;
    c.nThreads = 4;
    int found = 0, near = 0;
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
      c.seed = seed;
      const OptResult r = ParallelTemperingSA(c).minimize(f, s, {});
      std::printf("  rastrigin seed %llu: f = %.3g at (%.3f, %.3f, %.3f), %d evaluations\n",
                  static_cast<unsigned long long>(seed), r.bestF, r.bestX[0], r.bestX[1], r.bestX[2], r.nEvaluations);
      found += r.bestF < 0.05;
      near += r.bestF < 1.1;
    }
    // A global heuristic: both this port and pso_calibration.sa often stop one basin away
    // (validation/reports/F6_sa_numbers.md), which is why the optimisation uses several seeds.
    check(near == 5, "Rastrigin 3D: every seed in the global or a neighbouring basin");
    check(found >= 1, "Rastrigin 3D: global minimum found by at least one seed");
  }
  // ── Rosenbrock 4D on [-2, 2] with constraints x0 < x1 - (-0.5), x2 < x3 + 0.5: min 0 at (1,..) ──
  {
    ParamSpace s;
    for (int d = 0; d < 4; ++d) {
      s.names.push_back("x" + std::to_string(d));
      s.lo.push_back(-2);
      s.hi.push_back(2);
    }
    s.constraints = {{0, 1, -0.5}, {2, 3, -0.5}};
    std::atomic<int> infeasible{0};
    FunctionObjective f([&](const Params& x) {
      if (!(x[0] < x[1] + 0.5 && x[2] < x[3] + 0.5)) {
        ++infeasible;
      }
      double v = 0;
      for (std::size_t d = 0; d + 1 < x.size(); ++d) {
        v += 100 * std::pow(x[d + 1] - x[d] * x[d], 2) + std::pow(1 - x[d], 2);
      }
      return v;
    });
    SAConfig c;
    c.nChains = 12;
    c.nIters = 8000;
    c.tMax = 1;
    c.tMin = 1e-5;
    c.cooling = 0.998;
    c.stepMin = 1e-4;
    c.patience = 8000;
    c.tol = 1e-10;
    c.nThreads = 4;
    c.seed = 7;
    const OptResult r = ParallelTemperingSA(c).minimize(f, s, {{-1.5, -1.0, 0.0, 0.0}});
    std::printf("  rosenbrock: f = %.3g at (%.3f, %.3f, %.3f, %.3f)\n", r.bestF, r.bestX[0], r.bestX[1], r.bestX[2], r.bestX[3]);
    bool close = r.bestF < 0.05;
    for (double v : r.bestX) {
      close = close && std::abs(v - 1) < 0.3;
    }
    check(close, "Rosenbrock 4D with constraints: f < 0.05 near (1, 1, 1, 1)");
    check(infeasible == 0, "no infeasible point evaluated (only the seed may violate)");
  }
  // ── CutSet parameters ──
  {
    const char* y = R"(
cutset:
  name: t
  candidate: []
  event:
    - {var: n_charged, max: 6, optimize: {max: [2, 16]}}
  channels:
    - name: rho_e
      roles:
        - name: rho
          reco_id: 2
          gen_id: 1
          cuts:
            - {var: P, min: 2.0, max: 45.0, optimize: {min: [0, 10], max: [25, 46], gap: 5}}
        - name: e
          reco_id: -11
          gen_id: -11
          cuts:
            - {var: theta, gt: 0.3, lt: 2.8}
      pair:
        - {var: dR, min: 3.06, optimize: {min: [0, 3.1]}}
)";
    const CutSet cs = CutSet::fromNode(YAML::Load(y)["cutset"]);
    const auto p = cs.parameters();
    check(p.size() == 4 && p[0].label == "event/n_charged:max" && p[1].label == "rho_e/rho/P:min" &&
              p[2].label == "rho_e/rho/P:max" && p[3].label == "rho_e/pair/dR:min",
          "parameters: labels and order");
    const auto c = cs.constraints();
    check(c.size() == 1 && c[0].iMin == 1 && c[0].iMax == 2 && c[0].gap == 5, "constraints: P:min < P:max - 5");
    const auto l = cs.loosened().parameters();
    check(l[0].value == 16 && l[1].value == 0 && l[2].value == 46 && l[3].value == 0, "loosened: most open bounds");
    CutSet wp = cs;
    wp.setParameters({8, 5, 40, 2.5});
    const CutSet back = CutSet::fromNode(YAML::Load(wp.toYaml())["cutset"]);
    const auto& r = back.channels()[0];
    check(back.parameters().empty() && back.eventCuts()[0].hi == 8 && r.roles[0].cuts[0].lo == 5 &&
              r.roles[0].cuts[0].hi == 40 && r.roles[1].cuts[0].loStrict && r.roles[1].cuts[0].lo == 0.3 &&
              r.pairCuts[0].lo == 2.5 && r.roles[0].recoId == 2 && r.roles[1].genId == -11,
          "toYaml round trip of the frozen WP");
  }
  std::printf("%s\n", fail ? "FAIL" : "PASS");
  return fail ? 1 : 0;
}
