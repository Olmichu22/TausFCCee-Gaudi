#include "k4TauAnalysis/pol/SoftFit.h"

#include "k4TauAnalysis/pol/FastFit.h"

#include <unsupported/Eigen/AutoDiff>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace tautool::pol::soft {

namespace {
using AD = Eigen::AutoDiffScalar<Eigen::VectorXd>;
constexpr double kInf = std::numeric_limits<double>::infinity();

double val(double v) { return v; }
double val(const AD& v) { return v.value(); }

using std::sqrt;
AD sqrtS(const AD& v) { return sqrt(v); }
double sqrtS(double v) { return std::sqrt(v); }

// clip of fastfit (np.clip): the derivative is zero when the bound is active
template <class S> S clip(const S& v, double lo, double hi) {
  if (val(v) < lo) {
    return S(lo);
  }
  if (val(v) > hi) {
    return S(hi);
  }
  return v;
}

/// Solves A y = b (A small, square) by Gauss-Jordan with partial pivoting on the values.
/// Returns false if singular (as np.linalg.LinAlgError).
template <class S> bool solve(std::vector<std::vector<S>> A, std::vector<S>& b) {
  const std::size_t n = b.size();
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t piv = c;
    for (std::size_t r = c + 1; r < n; ++r) {
      if (std::abs(val(A[r][c])) > std::abs(val(A[piv][c]))) {
        piv = r;
      }
    }
    if (val(A[piv][c]) == 0.0) {
      return false;
    }
    std::swap(A[c], A[piv]);
    std::swap(b[c], b[piv]);
    for (std::size_t r = 0; r < n; ++r) {
      if (r == c) {
        continue;
      }
      const S f = A[r][c] / A[c][c];
      for (std::size_t k = c; k < n; ++k) {
        A[r][k] -= f * A[c][k];
      }
      b[r] -= f * b[c];
    }
  }
  for (std::size_t c = 0; c < n; ++c) {
    b[c] /= A[c][c];
  }
  return true;
}

template <class S> struct GH {
  std::vector<S> mu, r, grad;
  std::vector<std::vector<S>> g, H;
};

// fastfit._grad_hess
template <class S>
GH<S> gradHess(const std::vector<S>& th, const std::vector<S>& n, const std::vector<S>& a, const std::vector<S>& d,
               const std::vector<std::vector<S>>& bgs) {
  const std::size_t nb = n.size(), npar = th.size();
  GH<S> o;
  o.mu.resize(nb);
  o.r.resize(nb);
  o.g.assign(npar, std::vector<S>(nb));
  for (std::size_t k = 0; k < nb; ++k) {
    const S t = a[k] + 0.5 * th[1] * d[k];
    S mu = th[0] * t;
    for (std::size_t j = 0; j < bgs.size(); ++j) {
      mu += th[2 + j] * bgs[j][k];
    }
    o.mu[k] = mu;
    o.g[0][k] = t;
    o.g[1][k] = 0.5 * th[0] * d[k];
    for (std::size_t j = 0; j < bgs.size(); ++j) {
      o.g[2 + j][k] = bgs[j][k];
    }
    o.r[k] = 1.0 - n[k] / mu;
  }
  o.grad.assign(npar, S(0.0));
  o.H.assign(npar, std::vector<S>(npar, S(0.0)));
  for (std::size_t k = 0; k < nb; ++k) {
    const S wn = n[k] / (o.mu[k] * o.mu[k]);
    for (std::size_t i = 0; i < npar; ++i) {
      o.grad[i] += 2.0 * o.g[i][k] * o.r[k];
      for (std::size_t j = 0; j < npar; ++j) {
        o.H[i][j] += 2.0 * o.g[i][k] * wn * o.g[j][k];
      }
    }
  }
  S extra(0.0);
  for (std::size_t k = 0; k < nb; ++k) {
    extra += 0.5 * d[k] * o.r[k];
  }
  o.H[0][1] += 2.0 * extra;
  o.H[1][0] = o.H[0][1];
  return o;
}

/// fastfit.bin_fit without the MC propagation: returns sigma(P) (+inf on failure).
template <class S>
S binSigma(const std::vector<S>& n0, const std::vector<S>& p10, const std::vector<S>& m10, const std::vector<S>& bg0,
           const std::vector<S>& ext0, bool split, int nIter = 10) {
  std::vector<S> n, a, d, bg, ext;
  S sumSig(0.0);
  for (std::size_t k = 0; k < n0.size(); ++k) {
    if (val(n0[k]) > 0 || val(bg0[k]) > 0 || val(p10[k] + m10[k]) > 0) {
      n.push_back(n0[k]);
      a.push_back(0.5 * (p10[k] + m10[k]));
      d.push_back(p10[k] - m10[k]);
      bg.push_back(bg0[k]);
      ext.push_back(ext0[k]);
      sumSig += p10[k] + m10[k];
    }
  }
  const std::size_t nb = n.size();
  if (nb < 3 || val(sumSig) <= 0) {
    return S(kInf);
  }
  std::vector<std::vector<S>> comps;
  if (split) {
    std::vector<S> mig(nb);
    for (std::size_t k = 0; k < nb; ++k) {
      mig[k] = bg[k] - ext[k];
    }
    comps = {mig, ext};
  } else {
    comps = {bg};
  }
  std::vector<std::vector<S>> bgs;
  for (auto& c : comps) {
    double s = 0;
    for (const auto& v : c) {
      s += val(v);
    }
    if (s > 0) {
      bgs.push_back(c);
    }
  }
  const std::size_t npar = 2 + bgs.size();
  std::vector<S> th(npar, S(1.0));
  S num(0.0), den(0.0);
  for (std::size_t k = 0; k < nb; ++k) {
    num += (n[k] - bg[k] - a[k]) * d[k] * 0.5;
    den += 0.25 * d[k] * d[k];
  }
  th[1] = clip(S(num / (val(den) > 1e-30 ? den : S(1e-30))), -0.99, 0.99);
  for (int it = 0; it < nIter; ++it) {
    GH<S> gh = gradHess(th, n, a, d, bgs);
    if (std::any_of(gh.mu.begin(), gh.mu.end(), [](const S& m) { return val(m) <= 0; })) {
      return S(kInf);
    }
    std::vector<S> step = gh.grad;
    if (!solve(gh.H, step)) {
      return S(kInf);
    }
    double maxStep = 0;
    for (std::size_t i = 0; i < npar; ++i) {
      th[i] -= step[i];
      maxStep = std::max(maxStep, std::abs(val(step[i])));
    }
    th[1] = clip(th[1], -1.0, 1.0);
    if (maxStep < 1e-10) {
      break;
    }
  }
  const GH<S> gh = gradHess(th, n, a, d, bgs);
  if (std::any_of(gh.mu.begin(), gh.mu.end(), [](const S& m) { return val(m) <= 0; })) {
    return S(kInf);
  }
  // (H^-1)_{11}: solve H y = e_1
  std::vector<S> e1(npar, S(0.0));
  e1[1] = S(1.0);
  if (!solve(gh.H, e1)) {
    return S(kInf);
  }
  const S v = 2.0 * e1[1];
  return val(v) > 0 ? sqrtS(v) : S(kInf);
}

double ptauModel(double c, double at, double ae) { return -(at * (1 + c * c) + 2 * ae * c) / (1 + c * c + 2 * ae * at * c); }

/// sigma(A_tau) of fastfit.asym_fit: errors from the Jacobian at the reference point.
template <class S> S asymSigma(const std::vector<S>& sig, int nC) {
  constexpr double eps = 1e-6;
  S m00(0.0), m01(0.0), m11(0.0);
  int nOk = 0;
  const double step = 2.0 / nC;
  for (int b = 0; b < nC; ++b) {
    if (!std::isfinite(val(sig[b])) || !(val(sig[b]) > 0)) {
      continue;
    }
    ++nOk;
    const double lo = -1.0 + b * step, hi = b + 1 == nC ? 1.0 : -1.0 + (b + 1) * step;
    const double c = 0.5 * (lo + hi);
    const double at = fast::kATauRef, ae = fast::kAERef;
    const double j0 = (ptauModel(c, at + eps, ae) - ptauModel(c, at - eps, ae)) / (2 * eps);
    const double j1 = (ptauModel(c, at, ae + eps) - ptauModel(c, at, ae - eps)) / (2 * eps);
    const S w = 1.0 / (sig[b] * sig[b]);
    m00 += j0 * j0 * w;
    m01 += j0 * j1 * w;
    m11 += j1 * j1 * w;
  }
  if (nOk < 3) {
    return S(kInf);
  }
  const S det = m00 * m11 - m01 * m01;
  if (val(det) == 0.0) {
    return S(kInf);
  }
  return sqrtS(S(m11 / det));
}

template <class S> double run(const SoftTemplates& t, int level, bool split, std::vector<double>* grad) {
  const std::size_t P = t.nPar;
  const int nC = t.nCos, nX = t.nX;
  const std::size_t nb = static_cast<std::size_t>(nC) * nX;
  auto lift = [&](const SoftHist& h) {
    std::vector<S> out(nb);
    for (std::size_t b = 0; b < nb; ++b) {
      if constexpr (std::is_same_v<S, AD>) {
        out[b] = AD(h.val[b], Eigen::Map<const Eigen::VectorXd>(h.grad.data() + b * P, static_cast<Eigen::Index>(P)));
      } else {
        out[b] = h.val[b];
      }
    }
    return out;
  };
  const std::vector<S> sm = lift(t.sm), p1 = lift(t.p1), m1 = lift(t.m1);
  std::vector<S> bg = lift(t.mig), ext(nb, S(0.0));
  for (const auto& e : t.ext) {
    const std::vector<S> h = lift(e);
    for (std::size_t b = 0; b < nb; ++b) {
      bg[b] += h[b];
      ext[b] += h[b];
    }
  }
  std::vector<S> data(nb);
  for (std::size_t b = 0; b < nb; ++b) {
    data[b] = sm[b] + bg[b];
  }
  S result;
  if (level == 1) {
    auto sumCos = [&](const std::vector<S>& h) {
      std::vector<S> o(nX, S(0.0));
      for (int c = 0; c < nC; ++c) {
        for (int x = 0; x < nX; ++x) {
          o[x] += h[static_cast<std::size_t>(c) * nX + x];
        }
      }
      return o;
    };
    result = binSigma(sumCos(data), sumCos(p1), sumCos(m1), sumCos(bg), sumCos(ext), split);
  } else {
    std::vector<S> sig(nC);
    for (int c = 0; c < nC; ++c) {
      auto row = [&](const std::vector<S>& h) { return std::vector<S>(h.begin() + c * nX, h.begin() + (c + 1) * nX); };
      sig[c] = binSigma(row(data), row(p1), row(m1), row(bg), row(ext), split);
    }
    result = asymSigma(sig, nC);
  }
  if (grad) {
    grad->assign(P, 0.0);
    if constexpr (std::is_same_v<S, AD>) {
      if (std::isfinite(result.value()) && result.derivatives().size() == static_cast<Eigen::Index>(P)) {
        for (std::size_t p = 0; p < P; ++p) {
          (*grad)[p] = result.derivatives()[p];
        }
      }
    }
  }
  return val(result);
}
} // namespace

double fitError(const SoftTemplates& t, int level, bool split, std::vector<double>* grad) {
  return grad ? run<AD>(t, level, split, grad) : run<double>(t, level, split, nullptr);
}

double SoftFitObjective::value(const opt::Params& x) const {
  const double e = fitError(m_s.softTemplates(x, m_tau, m_cfg.half), m_cfg.level, m_cfg.split, nullptr);
  return std::isfinite(e) && e > 0 ? e / m_cfg.norm : 1e3;
}

double SoftFitObjective::valueAndGradient(const opt::Params& x, opt::Params& grad) const {
  const double e = fitError(m_s.softTemplates(x, m_tau, m_cfg.half), m_cfg.level, m_cfg.split, &grad);
  if (!std::isfinite(e) || e <= 0) {
    grad.assign(x.size(), 0.0);
    return 1e3;
  }
  for (double& g : grad) {
    g /= m_cfg.norm;
  }
  return e / m_cfg.norm;
}

} // namespace tautool::pol::soft
