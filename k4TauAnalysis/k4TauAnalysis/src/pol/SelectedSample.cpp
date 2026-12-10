#include "k4TauAnalysis/pol/SelectedSample.h"

#include "k4TauAnalysis/pol/Templates.h"
#include "k4TauAnalysis/pol/TreeSource.h"

#include "TROOT.h"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace tautool::pol {

Half halfFromString(const std::string& s) {
  if (s == "train") {
    return Half::Train;
  }
  if (s == "test") {
    return Half::Test;
  }
  if (s == "all") {
    return Half::All;
  }
  throw std::invalid_argument("unknown half " + s);
}

const char* halfName(Half h) { return h == Half::Train ? "train" : h == Half::Test ? "test" : "all"; }

namespace {
struct Row {
  std::uint8_t channel, cls, odd;
  std::int32_t bin;
  double wP1, wM1;
  std::vector<double> cols;
};

std::uint8_t truthClass(BgDef def, const EventRecord& r) {
  switch (def) {
  case BgDef::SS:
    return r.targetSignal && r.otherSignal ? 1 : 0;
  case BgDef::SA:
    return r.targetSignal && r.otherSignal ? 1 : r.targetSignal ? 2 : 0;
  case BgDef::TargetOnly:
    return r.targetSignal ? 1 : 0;
  }
  return 0;
}
} // namespace

SelectedSample::Templates SelectedSample::emptyTemplates() const {
  Templates t;
  t.sm = t.p1 = t.m1 = t.mig = fast::Hist2(m_nCos, m_nX);
  const std::size_t nExt = m_samples.samples.size() - 1;
  t.ext.assign(nExt, fast::Hist2(m_nCos, m_nX));
  t.raw.assign(nExt, 0.0);
  return t;
}

SelectedSample::SelectedSample(const SamplesConfig& samples, const CutSet& cs, int nThreads, int nX, int nCos,
                               long maxEntries)
    : m_cs(cs), m_samples(samples), m_nX(nX), m_nCos(nCos) {
  if (!cs.candidateCuts().empty()) {
    for (const auto& c : cs.candidateCuts()) {
      if (c.freeLo || c.freeHi) {
        throw std::invalid_argument("free candidate-level cuts change the pool: not supported by the precomputation");
      }
    }
  }
  ROOT::EnableThreadSafety();  // trees are read from several threads
  const CutSet loose = cs.loosened();
  // ── columns, in the parameter order of CutSet::forEachFreeEdge ──
  int p = 0;
  auto addColumns = [&](int channel, const auto& cuts) {
    for (const auto& c : cuts) {
      if (!c.freeLo && !c.freeHi) {
        continue;
      }
      Column col;
      col.channel = channel;
      col.lo = c.lo;
      col.hi = c.hi;
      col.loStrict = c.loStrict;
      col.hiStrict = c.hiStrict;
      col.pLo = c.freeLo ? p++ : -1;
      col.pHi = c.freeHi ? p++ : -1;
      m_columns.push_back(std::move(col));
    }
  };
  addColumns(-1, cs.eventCuts());
  const bool eventFree = !m_columns.empty();
  for (int ci = 0; ci < static_cast<int>(cs.channels().size()); ++ci) {
    const auto& ch = cs.channels()[ci];
    const std::size_t before = m_columns.size();
    for (const auto& r : ch.roles) {
      addColumns(ci, r.cuts);
    }
    addColumns(ci, ch.pairCuts);
    m_channelFixed.push_back(!eventFree && m_columns.size() == before);
  }
  m_nPar = static_cast<std::size_t>(p);
  for (const auto& par : cs.parameters()) {
    m_parLo.push_back(par.lo);
    m_parHi.push_back(par.hi);
  }
  if (m_nPar != cs.parameters().size()) {
    throw std::logic_error("SelectedSample: parameter bookkeeping mismatch");
  }
  m_fixed = emptyTemplates();

  // Column values of one event (NaN for the cuts of other channels)
  auto columnValues = [&](const EventData& ev, const SelectionResult& sel) {
    std::vector<double> out(m_columns.size(), std::nan(""));
    const auto pl = loose.pool(ev);
    const EventCtx ec{ev, pl};
    std::size_t k = 0;
    for (const auto& c : cs.eventCuts()) {
      if (c.freeLo || c.freeHi) {
        out[k++] = c.value(ec);
      }
    }
    for (int ci = 0; ci < static_cast<int>(cs.channels().size()); ++ci) {
      const auto& ch = cs.channels()[ci];
      const bool mine = ci == sel.channel;
      for (int r = 0; r < 2; ++r) {
        for (const auto& c : ch.roles[r].cuts) {
          if (c.freeLo || c.freeHi) {
            if (mine) {
              out[k] = c.value(TauCtx{ev, ev.taus[sel.tauOfRole[r]]});
            }
            ++k;
          }
        }
      }
      for (const auto& c : ch.pairCuts) {
        if (c.freeLo || c.freeHi) {
          if (mine) {
            out[k] = c.value(PairCtx{ev, ev.taus[sel.tauOfRole[0]], ev.taus[sel.tauOfRole[1]]});
          }
          ++k;
        }
      }
    }
    return out;
  };

  std::vector<std::array<int, 2>> ids;
  for (const auto& ch : cs.channels()) {
    ids.push_back({ch.roles[0].recoId, ch.roles[1].recoId});
  }
  for (std::size_t s = 0; s < samples.samples.size(); ++s) {
    const std::string& path = samples.samples[s].path;
    long n = TreeSource(path).entries();
    if (maxEntries > 0) {
      n = std::min(n, maxEntries);
    }
    const int nChunks = std::max(1, nThreads * 4);
    std::vector<std::vector<Row>> rows(nChunks);
    std::vector<Templates> fixedParts(nChunks, emptyTemplates());
    std::vector<std::size_t> fixedCount(nChunks, 0);
    const double w = samples.weight(s);
    auto work = [&](int k) {
      TreeSource src(path);
      EventData ev;
      const long lo = n * k / nChunks, hi = n * (k + 1) / nChunks;
      for (long i = lo; i < hi; ++i) {
        const auto pid = src.pairRecoIds(i);
        if (std::none_of(ids.begin(), ids.end(), [&](const auto& c) {
              return (pid[0] == c[0] && pid[1] == c[1]) || (pid[0] == c[1] && pid[1] == c[0]);
            })) {
          continue;
        }
        src.read(i, ev);
        const SelectionResult sel = loose.select(ev);
        if (!sel.pass) {
          continue;
        }
        const EventRecord rec = makeRecord(ev, sel, loose, samples.sin2eff);
        const double xb = std::floor((rec.x + 1.0) / 2.0 * nX), cb = std::floor((rec.y + 1.0) / 2.0 * nCos);
        if (!(xb >= 0 && xb < nX && cb >= 0 && cb < nCos)) {
          continue;  // cutopt._basic: idx >= 0
        }
        const auto bin = static_cast<std::int32_t>(cb) * nX + static_cast<std::int32_t>(xb);
        const std::uint8_t cls = truthClass(samples.bgDef, rec);
        if (m_channelFixed[sel.channel]) {
          Templates& t = fixedParts[k];
          ++fixedCount[k];
          if (s == 0) {
            if (cls == 1) {
              t.sm.v[bin] += w;
              t.p1.v[bin] += w * rec.w.aTauM1;  // weight-name swap of makeCosBins_MDecs
              t.m1.v[bin] += w * rec.w.aTauP1;
            } else if (cls == 0) {
              t.mig.v[bin] += w;
            }
          } else {
            t.ext[s - 1].v[bin] += w;
            t.raw[s - 1] += 1;
          }
          continue;
        }
        rows[k].push_back(Row{static_cast<std::uint8_t>(sel.channel), cls, static_cast<std::uint8_t>(i % 2), bin,
                              rec.w.aTauP1, rec.w.aTauM1, columnValues(ev, sel)});
      }
    };
    std::vector<std::thread> threads;
    std::mutex mtx;
    int next = 0;
    for (int t = 0; t < std::max(1, nThreads); ++t) {
      threads.emplace_back([&]() {
        for (;;) {
          int k;
          {
            std::lock_guard<std::mutex> lock(mtx);
            if (next >= nChunks) {
              return;
            }
            k = next++;
          }
          work(k);
        }
      });
    }
    for (auto& t : threads) {
      t.join();
    }
    for (int k = 0; k < nChunks; ++k) {
      const Templates& f = fixedParts[k];
      m_fixed.sm += f.sm;
      m_fixed.p1 += f.p1;
      m_fixed.m1 += f.m1;
      m_fixed.mig += f.mig;
      for (std::size_t e = 0; e < f.ext.size(); ++e) {
        m_fixed.ext[e] += f.ext[e];
        m_fixed.raw[e] += f.raw[e];
      }
      m_nFixedEvents += fixedCount[k];
      for (const Row& r : rows[k]) {
        m_sample.push_back(static_cast<std::uint8_t>(s));
        m_channel.push_back(r.channel);
        m_class.push_back(r.cls);
        m_odd.push_back(r.odd);
        m_bin.push_back(r.bin);
        m_wP1.push_back(r.wP1);
        m_wM1.push_back(r.wM1);
        for (std::size_t c = 0; c < m_columns.size(); ++c) {
          m_columns[c].v.push_back(r.cols[c]);
        }
      }
    }
  }
}

Evaluation SelectedSample::evaluate(const std::vector<double>& x, Half half, bool fullOnly, bool split) const {
  if (x.size() != m_nPar) {
    throw std::invalid_argument("SelectedSample::evaluate: wrong number of parameters");
  }
  Templates t = m_fixed;
  const std::size_t nExt = t.ext.size();
  const double factor = half == Half::All ? 1.0 : 2.0;
  const std::uint8_t wanted = half == Half::Test ? 1 : 0;
  std::vector<double> w(m_samples.samples.size());
  for (std::size_t s = 0; s < w.size(); ++s) {
    w[s] = m_samples.weight(s) * (s > 0 ? factor : 1.0);
  }
  // thresholds of every column at x
  struct Thr {
    const double* v;
    int channel;
    double lo, hi;
    bool loStrict, hiStrict;
  };
  std::vector<Thr> thr;
  for (const auto& c : m_columns) {
    thr.push_back({c.v.data(), c.channel, c.pLo >= 0 ? x[c.pLo] : c.lo, c.pHi >= 0 ? x[c.pHi] : c.hi, c.loStrict, c.hiStrict});
  }
  const std::size_t n = m_sample.size();
  for (std::size_t i = 0; i < n; ++i) {
    const std::uint8_t s = m_sample[i];
    if (s > 0 && half != Half::All && m_odd[i] != wanted) {
      continue;
    }
    bool pass = true;
    for (const Thr& c : thr) {
      if (c.channel >= 0 && c.channel != m_channel[i]) {
        continue;
      }
      const double v = c.v[i];
      if (!((c.loStrict ? v > c.lo : v >= c.lo) && (c.hiStrict ? v < c.hi : v <= c.hi))) {
        pass = false;
        break;
      }
    }
    if (!pass) {
      continue;
    }
    const std::int32_t b = m_bin[i];
    if (s == 0) {
      if (m_class[i] == 1) {
        t.sm.v[b] += w[0];
        t.p1.v[b] += w[0] * m_wM1[i];
        t.m1.v[b] += w[0] * m_wP1[i];
      } else if (m_class[i] == 0) {
        t.mig.v[b] += w[0];
      }
    } else {
      t.ext[s - 1].v[b] += w[s];
      t.raw[s - 1] += 1;
    }
  }
  fast::Hist2 bg = t.mig;
  std::vector<fast::ExtTemplate> ext;
  for (std::size_t e = 0; e < nExt; ++e) {
    bg += t.ext[e];
    ext.push_back({m_samples.samples[e + 1].tag, t.ext[e], w[e + 1]});
  }
  Evaluation out;
  out.fit = fast::fitAll(t.sm, t.p1, t.m1, bg, ext, fullOnly, split, 1);
  auto sum = [](const fast::Hist2& h) {
    double s = 0;
    for (double v : h.v) {
      s += v;
    }
    return s;
  };
  out.nSig = sum(t.sm);
  out.nMig = sum(t.mig);
  for (std::size_t e = 0; e < nExt; ++e) {
    out.extNames.push_back(m_samples.samples[e + 1].tag);
    out.nExt.push_back(sum(t.ext[e]));
    out.nExtRaw.push_back(t.raw[e]);
  }
  return out;
}

SoftTemplates SelectedSample::softTemplates(const std::vector<double>& x, double tauRel, Half half) const {
  if (x.size() != m_nPar) {
    throw std::invalid_argument("SelectedSample::softTemplates: wrong number of parameters");
  }
  const std::size_t P = m_nPar, nb = static_cast<std::size_t>(m_nCos) * m_nX;
  SoftTemplates t;
  t.nCos = m_nCos;
  t.nX = m_nX;
  t.nPar = P;
  auto init = [&](SoftHist& h, const fast::Hist2& fixed) {
    h.val = fixed.v;  // channels that do not depend on x: zero gradient
    h.grad.assign(nb * P, 0.0);
  };
  init(t.sm, m_fixed.sm);
  init(t.p1, m_fixed.p1);
  init(t.m1, m_fixed.m1);
  init(t.mig, m_fixed.mig);
  const std::size_t nExt = m_fixed.ext.size();
  t.ext.resize(nExt);
  for (std::size_t e = 0; e < nExt; ++e) {
    init(t.ext[e], m_fixed.ext[e]);
    t.extNames.push_back(m_samples.samples[e + 1].tag);
  }
  const double factor = half == Half::All ? 1.0 : 2.0;
  const std::uint8_t wanted = half == Half::Test ? 1 : 0;
  std::vector<double> w(m_samples.samples.size());
  for (std::size_t s = 0; s < w.size(); ++s) {
    w[s] = m_samples.weight(s) * (s > 0 ? factor : 1.0);
  }
  for (std::size_t e = 0; e < nExt; ++e) {
    t.extWeight.push_back(w[e + 1]);
  }
  // one soft edge: sigma(sign * (v - thr) / tau), d log sigma / d thr = -sign * (1 - sigma) / tau
  struct Edge {
    const double* v;
    int channel, p;
    double thr, sign, tau;
  };
  std::vector<Edge> edges;
  for (const auto& c : m_columns) {
    if (c.pLo >= 0) {
      edges.push_back({c.v.data(), c.channel, c.pLo, x[c.pLo], +1.0, tauRel * (m_parHi[c.pLo] - m_parLo[c.pLo])});
    }
    if (c.pHi >= 0) {
      edges.push_back({c.v.data(), c.channel, c.pHi, x[c.pHi], -1.0, tauRel * (m_parHi[c.pHi] - m_parLo[c.pHi])});
    }
  }
  std::vector<double> dlog(P);
  auto add = [&](SoftHist& h, std::int32_t b, double wt) {
    h.val[b] += wt;
    double* g = h.grad.data() + static_cast<std::size_t>(b) * P;
    for (std::size_t q = 0; q < P; ++q) {
      g[q] += wt * dlog[q];
    }
  };
  for (std::size_t i = 0; i < m_sample.size(); ++i) {
    const std::uint8_t s = m_sample[i];
    if (s > 0 && half != Half::All && m_odd[i] != wanted) {
      continue;
    }
    double soft = 1.0;
    std::fill(dlog.begin(), dlog.end(), 0.0);
    for (const Edge& e : edges) {
      if (e.channel >= 0 && e.channel != m_channel[i]) {
        continue;
      }
      const double z = e.sign * (e.v[i] - e.thr) / e.tau;
      // numerically stable logistic
      const double sg = z >= 0 ? 1.0 / (1.0 + std::exp(-z)) : std::exp(z) / (1.0 + std::exp(z));
      soft *= sg;
      dlog[e.p] += -e.sign * (1.0 - sg) / e.tau;
    }
    if (soft < 1e-300) {
      continue;
    }
    const std::int32_t b = m_bin[i];
    if (s == 0) {
      if (m_class[i] == 1) {
        add(t.sm, b, w[0] * soft);
        add(t.p1, b, w[0] * soft * m_wM1[i]);
        add(t.m1, b, w[0] * soft * m_wP1[i]);
      } else if (m_class[i] == 0) {
        add(t.mig, b, w[0] * soft);
      }
    } else {
      add(t.ext[s - 1], b, w[s] * soft);
    }
  }
  return t;
}

} // namespace tautool::pol
