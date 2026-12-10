#include "k4TauAnalysis/pol/Optimize.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <stdexcept>
#include <thread>

namespace tautool::pol::opt {

bool ParamSpace::feasible(const Params& x) const {
  return std::all_of(constraints.begin(), constraints.end(),
                     [&](const CutSet::Constraint& c) { return x[c.iMin] < x[c.iMax] - c.gap; });
}

ParamSpace ParamSpace::fromCutSet(const CutSet& cs) {
  ParamSpace s;
  for (const auto& p : cs.parameters()) {
    s.names.push_back(p.label);
    s.lo.push_back(p.lo);
    s.hi.push_back(p.hi);
  }
  s.constraints = cs.constraints();
  return s;
}

double IObjective::valueAndGradient(const Params& /*x*/, Params& /*grad*/) const {
  throw std::logic_error("this objective has no gradient");
}

std::vector<double> evaluateBatch(const IObjective& f, const std::vector<Params>& xs, int nThreads) {
  std::vector<double> out(xs.size());
  std::atomic<std::size_t> next{0};
  auto work = [&]() {
    for (std::size_t k = next++; k < xs.size(); k = next++) {
      out[k] = f.value(xs[k]);
    }
  };
  const int nt = std::max(1, std::min<int>(nThreads, static_cast<int>(xs.size())));
  std::vector<std::thread> th;
  for (int t = 1; t < nt; ++t) {
    th.emplace_back(work);
  }
  work();
  for (auto& t : th) {
    t.join();
  }
  return out;
}

namespace {
double reflect(double u) {
  // np.mod(u, 2) then mirror above 1
  u = std::fmod(u, 2.0);
  if (u < 0) {
    u += 2.0;
  }
  return u > 1.0 ? 2.0 - u : u;
}

std::vector<double> geomspace(double a, double b, int n) {
  std::vector<double> out(n);
  if (n == 1) {
    out[0] = a;
    return out;
  }
  const double la = std::log10(a), lb = std::log10(b);
  for (int k = 0; k < n; ++k) {
    out[k] = std::pow(10.0, la + (lb - la) * k / (n - 1));
  }
  out[0] = a;
  out[n - 1] = b;
  return out;
}
} // namespace

OptResult ParallelTemperingSA::minimize(const IObjective& f, const ParamSpace& space, const std::vector<Params>& seeds) {
  const SAConfig& c = m_cfg;
  std::mt19937_64 rng(c.seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const std::size_t dim = space.dim();
  const int K = c.nChains;
  auto toX = [&](const Params& u) {
    Params x(dim);
    for (std::size_t d = 0; d < dim; ++d) {
      x[d] = space.lo[d] + u[d] * (space.hi[d] - space.lo[d]);
    }
    return x;
  };
  auto feasible = [&](const Params& u) { return space.feasible(toX(u)); };
  OptResult res;
  auto evaluate = [&](const std::vector<Params>& us) {
    std::vector<Params> xs;
    for (const auto& u : us) {
      xs.push_back(toX(u));
    }
    res.nEvaluations += static_cast<int>(xs.size());
    return evaluateBatch(f, xs, c.nThreads);
  };
  const double tTopFloor = c.tMaxFinal >= 0 ? c.tMaxFinal : 2.0 * c.tMin;
  auto ladder = [&](int it) {
    if (K == 1) {
      return std::vector<double>{c.tMin};
    }
    const double tTop = std::max(tTopFloor, c.tMax * std::pow(c.cooling, it));
    return geomspace(c.tMin, tTop, K);
  };
  const std::vector<double> T0 = ladder(0);
  std::vector<double> sigma(K);
  for (int k = 0; k < K; ++k) {
    sigma[k] = std::clamp(c.stepFrac * std::sqrt(T0[k] / c.tMin), c.stepMin, c.stepMax);
  }
  // ── initial states ──
  std::vector<Params> U(K, Params(dim));
  for (int k = 0; k < K; ++k) {
    for (auto& v : U[k]) {
      v = uni(rng);
    }
    for (int r = 0; r < c.maxResample && !feasible(U[k]); ++r) {
      for (auto& v : U[k]) {
        v = uni(rng);
      }
    }
  }
  for (std::size_t k = 0; k < std::min<std::size_t>(seeds.size(), K); ++k) {
    if (seeds[k].size() != dim) {
      throw std::invalid_argument("seed with the wrong dimension");
    }
    for (std::size_t d = 0; d < dim; ++d) {
      const double x = std::clamp(seeds[k][d], space.lo[d], space.hi[d]);
      U[k][d] = (x - space.lo[d]) / (space.hi[d] - space.lo[d]);
    }
  }
  std::vector<double> E = evaluate(U);
  int bi = static_cast<int>(std::min_element(E.begin(), E.end()) - E.begin());
  Params bestU = U[bi];
  double bestF = E[bi];
  res.historyBest.push_back(bestF);
  res.energies.push_back(E);
  res.temperatures.push_back(T0);
  res.stepSizes.push_back(sigma);
  std::vector<double> nProp(K, 0.0), nAcc(K, 0.0);
  int noImprove = 0;

  for (int it = 1; it <= c.nIters; ++it) {
    const std::vector<double> T = ladder(it);
    // ── proposals ──
    std::vector<Params> prop(K, Params(dim));
    std::vector<int> idx;
    for (int k = 0; k < K; ++k) {
      for (int r = 0; r < c.maxResample; ++r) {
        Params cand(dim);
        for (std::size_t d = 0; d < dim; ++d) {
          cand[d] = reflect(U[k][d] + sigma[k] * gauss(rng));
        }
        if (feasible(cand)) {
          prop[k] = cand;
          idx.push_back(k);
          break;
        }
      }
    }
    std::vector<Params> batch;
    for (int k : idx) {
      batch.push_back(prop[k]);
    }
    const std::vector<double> Eb = evaluate(batch);
    std::vector<double> Enew(K, std::numeric_limits<double>::infinity());
    for (std::size_t j = 0; j < idx.size(); ++j) {
      Enew[idx[j]] = Eb[j];
    }
    // ── Metropolis ──
    int nAccepted = 0;
    for (int k : idx) {
      const double dE = Enew[k] - E[k];
      if (dE <= 0 || uni(rng) < std::exp(-dE / T[k])) {
        U[k] = prop[k];
        E[k] = Enew[k];
        nAcc[k] += 1;
        ++nAccepted;
      }
      nProp[k] += 1;
    }
    // ── best over everything evaluated ──
    if (!idx.empty()) {
      int j = idx[0];
      for (int k : idx) {
        if (Enew[k] < Enew[j]) {
          j = k;
        }
      }
      if (Enew[j] + c.tol < bestF) {
        bestU = prop[j];
        bestF = Enew[j];
        noImprove = 0;
      } else {
        ++noImprove;
      }
    } else {
      ++noImprove;
    }
    // ── replica exchange between neighbours (alternate even / odd pairs) ──
    int nSwaps = 0;
    if (c.swapEvery && it % c.swapEvery == 0) {
      for (int k = it % 2; k < K - 1; k += 2) {
        const double arg = (1.0 / T[k] - 1.0 / T[k + 1]) * (E[k] - E[k + 1]);
        if (arg >= 0 || uni(rng) < std::exp(arg)) {
          std::swap(U[k], U[k + 1]);
          std::swap(E[k], E[k + 1]);
          ++nSwaps;
        }
      }
    }
    // ── step-size adaptation ──
    if (it % c.adaptEvery == 0) {
      for (int k = 0; k < K; ++k) {
        const double rate = nProp[k] > 0 ? nAcc[k] / nProp[k] : c.targetAccept;
        sigma[k] = std::clamp(sigma[k] * std::exp(c.adaptGain * (rate - c.targetAccept)), c.stepMin, c.stepMax);
        nProp[k] = nAcc[k] = 0;
      }
    }
    res.historyBest.push_back(bestF);
    res.energies.push_back(E);
    res.temperatures.push_back(T);
    res.stepSizes.push_back(sigma);
    if (c.verbose) {
      const auto [smin, smax] = std::minmax_element(sigma.begin(), sigma.end());
      std::printf("[SA] iter=%3d best=%.6f cold=%.6f T=[%.4f..%.4f] accepted=%d/%zu swaps=%d sigma=[%.4f..%.4f]\n", it,
                  bestF, E[0], T.front(), T.back(), nAccepted, idx.size(), nSwaps, *smin, *smax);
      std::fflush(stdout);
    }
    if (noImprove >= c.patience) {
      if (c.verbose) {
        std::printf("[SA] no improvement in %d iterations: stopping.\n", c.patience);
      }
      break;
    }
  }
  res.bestX = toX(bestU);
  res.bestF = bestF;
  return res;
}

// ── AnnealedAdam ────────────────────────────────────────────────────────────
Params project(const ParamSpace& space, Params x) {
  for (int pass = 0; pass < 3; ++pass) {
    for (std::size_t d = 0; d < x.size(); ++d) {
      x[d] = std::clamp(x[d], space.lo[d], space.hi[d]);
    }
    bool ok = true;
    for (const auto& c : space.constraints) {
      if (!(x[c.iMin] < x[c.iMax] - c.gap)) {
        ok = false;
        const double mid = 0.5 * (x[c.iMin] + x[c.iMax]);
        const double half = 0.5 * c.gap + 1e-6 * (space.hi[c.iMax] - space.lo[c.iMin]);
        x[c.iMin] = mid - half;
        x[c.iMax] = mid + half;
      }
    }
    if (ok) {
      break;
    }
  }
  return x;
}

OptResult AnnealedAdam::minimize(const IObjective& f, const ParamSpace& space, const std::vector<Params>& seeds) {
  if (!f.hasGradient()) {
    throw std::invalid_argument("AnnealedAdam needs an objective with gradient");
  }
  auto* smooth = dynamic_cast<const ISmoothedObjective*>(&f);
  const std::size_t dim = space.dim();
  OptResult best;
  best.bestF = std::numeric_limits<double>::infinity();
  for (std::size_t sd = 0; sd < seeds.size(); ++sd) {
    Params x = project(space, seeds[sd]);
    std::vector<double> hist;
    double fx = 0;
    int nEval = 0;
    for (double tau : m_cfg.softness) {
      if (smooth) {
        const_cast<ISmoothedObjective*>(smooth)->setSoftness(tau);
      }
      std::vector<double> m(dim, 0.0), v(dim, 0.0);
      for (int it = 1; it <= m_cfg.itersPerStage; ++it) {
        Params g;
        fx = f.valueAndGradient(x, g);
        ++nEval;
        hist.push_back(fx);
        for (std::size_t d = 0; d < dim; ++d) {
          const double span = space.hi[d] - space.lo[d];
          const double gu = g[d] * span;  // gradient in unit coordinates
          m[d] = m_cfg.beta1 * m[d] + (1 - m_cfg.beta1) * gu;
          v[d] = m_cfg.beta2 * v[d] + (1 - m_cfg.beta2) * gu * gu;
          const double mh = m[d] / (1 - std::pow(m_cfg.beta1, it));
          const double vh = v[d] / (1 - std::pow(m_cfg.beta2, it));
          x[d] -= span * m_cfg.lr * mh / (std::sqrt(vh) + m_cfg.eps);
        }
        x = project(space, x);
      }
      fx = f.value(x);
      ++nEval;
      if (m_cfg.verbose) {
        std::printf("[Adam] seed %zu softness %.4g: f = %.6f\n", sd, tau, fx);
        std::fflush(stdout);
      }
    }
    best.nEvaluations += nEval;
    if (fx < best.bestF) {
      best.bestF = fx;
      best.bestX = x;
      best.historyBest = hist;
    }
  }
  return best;
}

// ── FitObjective ─────────────────────────────────────────────────────────────
double FitObjective::error(const Evaluation& e, const FitObjectiveConfig& cfg) {
  const double sig = cfg.level == 1 ? e.fit.sigmaPfull : e.fit.asym.sigmaATau;
  const double mc = cfg.level == 1 ? e.fit.mcPfull : e.fit.asym.mcATau;
  double v = sig * sig;
  if (cfg.withMc) {
    v += (cfg.mcScale * mc) * (cfg.mcScale * mc);
  }
  return std::isfinite(v) && v > 0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
}

double FitObjective::value(const Params& x) const {
  try {
    const Evaluation e = m_s.evaluate(x, m_cfg.half, m_cfg.level == 1, m_cfg.split);
    const double err = error(e, m_cfg);
    if (!std::isfinite(err)) {
      return 1e3;
    }
    return err / m_cfg.norm;
  } catch (const std::exception&) {
    return 1e3;
  }
}

} // namespace tautool::pol::opt
