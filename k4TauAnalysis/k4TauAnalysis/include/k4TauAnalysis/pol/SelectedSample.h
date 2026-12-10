#pragma once
// Pre-computed sample for the cut optimisation (design doc §2, O1-O2; port of cutopt.load /
// evaluate).
//
// The samples are read once with the loosened CutSet. For every selected event it keeps the
// template bin, the truth class, the A_tau weights and the value of every cut with a free edge.
// An evaluation at a parameter vector x then only compares stored values with thresholds,
// fills the templates and runs the fast fit: no tree is read again.
//
// Rules taken from cutopt.py:
//   - events outside the template range are dropped (cutopt._basic: idx >= 0);
//   - the external backgrounds are split into halves by entry parity (train = even, test = odd)
//     with twice the weight; the signal sample is always used in full;
//   - a channel without free cuts (and with no free event cut) does not depend on x: it is
//     filled once with the full samples, whatever the half (cutopt.fixed_mu_full);
//   - the per-event weight of an external, used for its MC statistics, is the one of the
//     half (2 w in train / test).
#include "k4TauAnalysis/pol/FastFit.h"
#include "k4TauAnalysis/pol/Samples.h"
#include "k4TauAnalysis/pol/Selection.h"

#include <cstdint>
#include <string>
#include <vector>

namespace tautool::pol {

enum class Half { Train, Test, All };
Half halfFromString(const std::string& s);
const char* halfName(Half h);

/// Templates with soft cuts (design doc §2.1) and their gradient with respect to x.
/// val[b] and grad[b * nPar + p] for every template, bins row-major (cos, X).
struct SoftHist {
  std::vector<double> val, grad;
};
struct SoftTemplates {
  int nCos = 0, nX = 0;
  std::size_t nPar = 0;
  SoftHist sm, p1, m1, mig;
  std::vector<SoftHist> ext;
  std::vector<std::string> extNames;
  std::vector<double> extWeight;  // per-event weight of each external in this half
};

struct Evaluation {
  fast::Result fit;
  double nSig = 0, nMig = 0;
  std::vector<std::string> extNames;  // external samples, in configuration order
  std::vector<double> nExt;           // weighted yields
  std::vector<double> nExtRaw;        // raw MC events
};

class SelectedSample {
public:
  SelectedSample(const SamplesConfig& samples, const CutSet& cs, int nThreads, int nX = 50, int nCos = 20,
                 long maxEntries = -1);

  const CutSet& cutSet() const { return m_cs; }
  std::size_t nParameters() const { return m_nPar; }
  std::size_t size() const { return m_sample.size(); }
  std::size_t sizeFixed() const { return m_nFixedEvents; }

  /// Templates and fast fit at x (thread-safe).
  Evaluation evaluate(const std::vector<double>& x, Half half, bool fullOnly, bool split) const;

  /// Templates with every free edge replaced by a sigmoid of width tauRel * (bound range of its
  /// parameter), and their analytic gradient (thread-safe). tauRel -> 0 gives the hard cuts.
  SoftTemplates softTemplates(const std::vector<double>& x, double tauRel, Half half) const;

  /// Bounds of the parameters (from the CutSet).
  const std::vector<double>& parLo() const { return m_parLo; }
  const std::vector<double>& parHi() const { return m_parHi; }

private:
  struct Column {
    int channel = -1;  // -1: event level (applies to every channel)
    std::vector<double> v;
    double lo, hi;
    bool loStrict, hiStrict;
    int pLo = -1, pHi = -1;  // index of the free edges in x
  };
  struct Templates {
    fast::Hist2 sm, p1, m1, mig;
    std::vector<fast::Hist2> ext;
    std::vector<double> raw;
  };
  Templates emptyTemplates() const;

  CutSet m_cs;
  SamplesConfig m_samples;
  int m_nX, m_nCos;
  std::size_t m_nPar = 0;
  std::vector<double> m_parLo, m_parHi;
  std::vector<bool> m_channelFixed;
  std::vector<Column> m_columns;
  // per stored event (channels that depend on x)
  std::vector<std::uint8_t> m_sample, m_channel, m_class, m_odd;  // class: 0 mig, 1 signal, 2 dropped
  std::vector<std::int32_t> m_bin;
  std::vector<double> m_wP1, m_wM1;
  // channels that do not depend on x, full samples
  Templates m_fixed;
  std::size_t m_nFixedEvents = 0;
};

} // namespace tautool::pol
