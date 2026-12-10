#include "k4TauAnalysis/pol/FastFit.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>

namespace tautool::pol::fast {

std::vector<double> Hist2::sumCos() const {
  std::vector<double> out(nX, 0.0);
  for (int c = 0; c < nCos; ++c) {
    for (int x = 0; x < nX; ++x) {
      out[x] += at(c, x);
    }
  }
  return out;
}

Hist2& Hist2::operator+=(const Hist2& o) {
  for (std::size_t k = 0; k < v.size(); ++k) {
    v[k] += o.v[k];
  }
  return *this;
}

namespace {
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;

struct GH {
  Vec mu, r, grad;
  Mat g, H;
};

// mu = s (a + P d / 2) + sum_j b_j bgs[j]  (fastfit._grad_hess)
GH gradHess(const Vec& th, const Vec& n, const Vec& a, const Vec& d, const Mat& bgs) {
  const int nb = static_cast<int>(n.size()), nbg = static_cast<int>(bgs.rows());
  const double s = th[0], P = th[1];
  GH o;
  const Vec t = a + 0.5 * P * d;
  o.mu = s * t;
  for (int j = 0; j < nbg; ++j) {
    o.mu += th[2 + j] * bgs.row(j).transpose();
  }
  o.g.resize(2 + nbg, nb);
  o.g.row(0) = t.transpose();
  o.g.row(1) = (0.5 * s * d).transpose();
  for (int j = 0; j < nbg; ++j) {
    o.g.row(2 + j) = bgs.row(j);
  }
  o.r = (1.0 - (n.array() / o.mu.array())).matrix();
  o.grad = 2 * (o.g.array().rowwise() * o.r.transpose().array()).rowwise().sum().matrix();
  const Vec wn = (n.array() / o.mu.array().square()).matrix();
  o.H = 2 * (o.g.array().rowwise() * wn.transpose().array()).matrix() * o.g.transpose();
  o.H(0, 1) += 2 * (0.5 * d.array() * o.r.array()).sum();
  o.H(1, 0) = o.H(0, 1);
  return o;
}

double ptauModel(double c, double at, double ae) { return -(at * (1 + c * c) + 2 * ae * c) / (1 + c * c + 2 * ae * at * c); }

Mat jacobian(const std::vector<double>& c, double at, double ae) {
  constexpr double eps = 1e-6;
  Mat J(2, c.size());
  for (std::size_t k = 0; k < c.size(); ++k) {
    J(0, k) = (ptauModel(c[k], at + eps, ae) - ptauModel(c[k], at - eps, ae)) / (2 * eps);
    J(1, k) = (ptauModel(c[k], at, ae + eps) - ptauModel(c[k], at, ae - eps)) / (2 * eps);
  }
  return J;
}
} // namespace

BinFit binFit(std::vector<double> n, std::vector<double> p1, std::vector<double> m1, std::vector<double> bg,
              std::vector<External> ext, bool split, int nIter) {
  const std::size_t nExt = ext.size();
  BinFit out{0.0, kInf, std::vector<double>(nExt, 0.0)};
  // keep the bins with any content
  std::vector<std::size_t> keep;
  for (std::size_t k = 0; k < n.size(); ++k) {
    if (n[k] > 0 || bg[k] > 0 || p1[k] + m1[k] > 0) {
      keep.push_back(k);
    }
  }
  const int nb = static_cast<int>(keep.size());
  Vec N(nb), A(nb), D(nb), BG(nb);
  std::vector<Vec> E(nExt, Vec(nb));
  double sumSig = 0;
  for (int i = 0; i < nb; ++i) {
    const std::size_t k = keep[i];
    N[i] = n[k];
    A[i] = 0.5 * (p1[k] + m1[k]);
    D[i] = p1[k] - m1[k];
    BG[i] = bg[k];
    sumSig += p1[k] + m1[k];
    for (std::size_t e = 0; e < nExt; ++e) {
      E[e][i] = ext[e].t[k];
    }
  }
  if (nb < 3 || sumSig <= 0) {
    out.pol = 0.0;
    return out;
  }
  Vec extSum = Vec::Zero(nb);
  for (const auto& e : E) {
    extSum += e;
  }
  std::vector<Vec> comps;
  int extRow = 0;
  if (split) {
    if (nExt == 0) {
      throw std::invalid_argument("split mode needs the external background templates");
    }
    comps = {BG - extSum, extSum};
    extRow = 1;
  } else {
    comps = {BG};
  }
  std::vector<int> use;
  for (int k = 0; k < static_cast<int>(comps.size()); ++k) {
    if (comps[k].sum() > 0) {
      use.push_back(k);
    }
  }
  Mat bgs(use.size(), nb);
  for (std::size_t j = 0; j < use.size(); ++j) {
    bgs.row(j) = comps[use[j]].transpose();
  }
  int jb = -1;
  for (std::size_t j = 0; j < use.size(); ++j) {
    if (use[j] == extRow) {
      jb = 2 + static_cast<int>(j);
    }
  }
  const int npar = 2 + static_cast<int>(use.size());
  Vec th = Vec::Ones(npar);
  th[1] = std::clamp(((N - BG - A).array() * D.array() * 0.5).sum() / std::max((0.25 * D.array() * D.array()).sum(), 1e-30),
                     -0.99, 0.99);
  for (int it = 0; it < nIter; ++it) {
    const GH gh = gradHess(th, N, A, D, bgs);
    if ((gh.mu.array() <= 0).any()) {
      out.pol = th[1];
      return out;
    }
    Eigen::FullPivLU<Mat> lu(gh.H);
    if (!lu.isInvertible()) {
      out.pol = th[1];
      return out;
    }
    const Vec step = lu.solve(gh.grad);
    th -= step;
    th[1] = std::clamp(th[1], -1.0, 1.0);
    if (step.cwiseAbs().maxCoeff() < 1e-10) {
      break;
    }
  }
  const GH gh = gradHess(th, N, A, D, bgs);
  out.pol = th[1];
  if ((gh.mu.array() <= 0).any()) {
    return out;
  }
  Eigen::FullPivLU<Mat> lu(gh.H);
  if (!lu.isInvertible()) {
    return out;
  }
  const Mat Hinv = lu.inverse();
  const double v = 2.0 * Hinv(1, 1);
  out.sigma = v > 0 ? std::sqrt(v) : kInf;
  if (jb >= 0) {
    Mat dG = 2 * (gh.g.array().rowwise() * (N.array() * th[jb] / gh.mu.array().square()).transpose()).matrix();
    dG.row(jb) += 2 * gh.r.transpose();
    const Vec dP = -(Hinv.row(1) * dG).transpose();
    for (std::size_t e = 0; e < nExt; ++e) {
      if (ext[e].w > 0) {
        out.varMc[e] = (dP.array().square() * ext[e].w * E[e].array()).sum();
      }
    }
  }
  return out;
}

AsymFit asymFit(const std::vector<double>& centres, const std::vector<double>& pol, const std::vector<double>& sig,
                const std::vector<double>* varMc) {
  AsymFit out;
  std::vector<double> c, y, w, vm;
  for (std::size_t k = 0; k < centres.size(); ++k) {
    if (std::isfinite(sig[k]) && sig[k] > 0) {
      c.push_back(centres[k]);
      y.push_back(pol[k]);
      w.push_back(1.0 / (sig[k] * sig[k]));
      if (varMc) {
        vm.push_back((*varMc)[k]);
      }
    }
  }
  if (c.size() < 3) {
    return out;
  }
  const int n = static_cast<int>(c.size());
  const Eigen::Map<const Vec> W(w.data(), n), Y(y.data(), n);
  Eigen::Vector2d A(kATauRef, kAERef);
  for (int it = 0; it < 20; ++it) {
    const Mat Jc = jacobian(c, A[0], A[1]);
    Vec res(n);
    for (int k = 0; k < n; ++k) {
      res[k] = Y[k] - ptauModel(c[k], A[0], A[1]);
    }
    const Mat JW = Jc.array().rowwise() * W.transpose().array();
    Eigen::FullPivLU<Mat> lu(JW * Jc.transpose());
    if (!lu.isInvertible()) {
      break;
    }
    const Eigen::Vector2d step = lu.solve(JW * res);
    A = (A + step).cwiseMax(0.0).cwiseMin(0.2);
    if (step.cwiseAbs().maxCoeff() < 1e-9) {
      break;
    }
  }
  const Mat J = jacobian(c, kATauRef, kAERef);
  const Mat JW = J.array().rowwise() * W.transpose().array();
  Eigen::FullPivLU<Mat> lu(JW * J.transpose());
  if (!lu.isInvertible()) {
    return out;
  }
  const Mat cov = lu.inverse();
  const Mat C = cov * JW;
  out.aTau = A[0];
  out.aE = A[1];
  out.sigmaATau = std::sqrt(cov(0, 0));
  out.sigmaAE = std::sqrt(cov(1, 1));
  if (varMc) {
    const Eigen::Map<const Vec> V(vm.data(), n);
    out.mcATau = std::sqrt((C.row(0).transpose().array().square() * V.array()).sum());
    out.mcAE = std::sqrt((C.row(1).transpose().array().square() * V.array()).sum());
  }
  return out;
}

Hist2 rebinX(const Hist2& h, int rebin) {
  if (rebin <= 1) {
    return h;
  }
  Hist2 o(h.nCos, h.nX / rebin);
  for (int c = 0; c < h.nCos; ++c) {
    for (int x = 0; x < o.nX; ++x) {
      for (int k = 0; k < rebin; ++k) {
        o.at(c, x) += h.at(c, x * rebin + k);
      }
    }
  }
  return o;
}

Result fitAll(Hist2 sm, Hist2 p1, Hist2 m1, Hist2 bg, std::vector<ExtTemplate> ext, bool fullOnly, bool split, int rebin,
              const Hist2* dataIn) {
  Result out;
  sm = rebinX(sm, rebin);
  p1 = rebinX(p1, rebin);
  m1 = rebinX(m1, rebin);
  bg = rebinX(bg, rebin);
  for (auto& e : ext) {
    e.t = rebinX(e.t, rebin);
  }
  Hist2 data;
  if (dataIn) {
    data = rebinX(*dataIn, rebin);
  } else {
    data = sm;
    data += bg;
  }
  std::vector<External> extFull;
  for (const auto& e : ext) {
    extFull.push_back({e.name, e.t.sumCos(), e.w});
  }
  const BinFit f = binFit(data.sumCos(), p1.sumCos(), m1.sumCos(), bg.sumCos(), extFull, split);
  out.sigmaPfull = f.sigma;
  out.pFull = f.pol;
  double vf = 0;
  for (double v : f.varMc) {
    vf += v;
  }
  out.mcPfull = std::sqrt(vf);
  if (fullOnly) {
    return out;
  }
  const int nC = sm.nCos;
  std::vector<double> centres(nC), pols(nC), errs(nC), vsum(nC, 0.0);
  std::vector<std::vector<double>> vmc(nC);
  for (int b = 0; b < nC; ++b) {
    // np.linspace(-1, 1, nC + 1) edges
    const double step = 2.0 / nC;
    const double lo = -1.0 + b * step, hi = b + 1 == nC ? 1.0 : -1.0 + (b + 1) * step;
    centres[b] = 0.5 * (lo + hi);
    std::vector<External> eb;
    for (const auto& e : ext) {
      eb.push_back({e.name, e.t.row(b), e.w});
    }
    const BinFit r = binFit(data.row(b), p1.row(b), m1.row(b), bg.row(b), eb, split);
    pols[b] = r.pol;
    errs[b] = r.sigma;
    vmc[b] = r.varMc;
    for (double v : r.varMc) {
      vsum[b] += v;
    }
  }
  out.asym = asymFit(centres, pols, errs, ext.empty() ? nullptr : &vsum);
  for (std::size_t i = 0; i < ext.size(); ++i) {
    std::vector<double> vi(nC);
    for (int b = 0; b < nC; ++b) {
      vi[b] = vmc[b][i];
    }
    const AsymFit r = asymFit(centres, pols, errs, &vi);
    out.mcATauByComponent.push_back(r.mcATau);
    out.mcAEByComponent.push_back(r.mcAE);
  }
  return out;
}

} // namespace tautool::pol::fast
