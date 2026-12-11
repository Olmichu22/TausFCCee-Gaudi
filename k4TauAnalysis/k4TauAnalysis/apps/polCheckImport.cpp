// polCheckImport: F2 gate. Reads every event of a podio file written by polImportMDecsTree and
// the same entry of the original MDecs tree, and compares
//   (a) every EventData field the analysis uses (podio round trip),
//   (b) the selection decision and the template record (CutSet::select + makeRecord) on both,
//   (c) optionally, the PolSelection output (PolEvents) against the record from the tree.
//
//   polCheckImport --tree T.root --podio P.root --cutset C.yaml [--selection] [--sin2eff S]
//                  [--max-events N]
#include "k4TauAnalysis/pol/PodioSource.h"
#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/Templates.h"
#include "k4TauAnalysis/pol/TreeSource.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>

using namespace tautool::pol;

namespace {
struct Stat {
  double maxAbs = 0, maxRel = 0;
  long nOver = 0, n = 0;
  long worstEntry = -1;
};

class Comparator {
public:
  void cmp(const std::string& field, double a, double b, double relTol, long entry) {
    Stat& s = m_stats[field];
    ++s.n;
    if (a == b) {
      return;
    }
    const double d = std::abs(a - b), r = d / std::max(std::abs(a), std::abs(b));
    if (d > s.maxAbs) {
      s.maxAbs = d;
    }
    if (r > s.maxRel) {
      s.maxRel = r;
      s.worstEntry = entry;
    }
    if (r > relTol && d > relTol) {
      ++s.nOver;
    }
  }
  void exact(const std::string& field, long a, long b, long entry) { cmp(field, a, b, 0.0, entry); }
  // Angles compared on the unit circle (phi conventions may differ by 2 pi)
  void angle(const std::string& field, double a, double b, double tol, long entry) {
    cmp(field, std::abs(std::remainder(a - b, 2 * M_PI)) + 1.0, 1.0, tol, entry);  // abs diff (rel ~ abs)
  }
  bool report() const {
    bool ok = true;
    std::printf("| Campo | N | máx. abs | máx. rel | fuera de tol. | peor entrada |\n| --- | --- | --- | --- | --- | --- |\n");
    for (const auto& [k, s] : m_stats) {
      std::printf("| %s | %ld | %.3g | %.3g | %ld | %ld |\n", k.c_str(), s.n, s.maxAbs, s.maxRel, s.nOver, s.worstEntry);
      ok = ok && s.nOver == 0;
    }
    return ok;
  }

private:
  std::map<std::string, Stat> m_stats;
};

void compareKin(Comparator& c, const std::string& pre, const Kinematics& a, const Kinematics& b, double tol, long e,
                bool withMass) {
  c.cmp(pre + ".p", a.p, b.p, tol, e);
  if (a.p > 0) {
    c.cmp(pre + ".theta", a.theta, b.theta, tol, e);
    c.angle(pre + ".phi", a.phi, b.phi, tol, e);
  }
  c.cmp(pre + ".e", a.e, b.e, tol, e);
  if (withMass) {
    c.cmp(pre + ".m", a.m, b.m, tol, e);
  }
}
} // namespace

int main(int argc, char** argv) {
  std::string treePath, podioPath, cutsetPath;
  bool checkSelection = false;
  double sin2eff = 0.2315, tol = 1e-12, tolPion = 1e-6;
  long maxEvents = -1;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "--tree") {
      treePath = next();
    } else if (a == "--podio") {
      podioPath = next();
    } else if (a == "--cutset") {
      cutsetPath = next();
    } else if (a == "--selection") {
      checkSelection = true;
    } else if (a == "--sin2eff") {
      sin2eff = std::stod(next());
    } else if (a == "--tol") {
      tol = std::stod(next());
    } else if (a == "--max-events") {
      maxEvents = std::stol(next());
    } else {
      std::cerr << "unknown option " << a << "\n";
      return 2;
    }
  }
  if (treePath.empty() || podioPath.empty() || cutsetPath.empty()) {
    std::cerr << "usage: polCheckImport --tree T.root --podio P.root --cutset C.yaml [--selection]\n";
    return 2;
  }
  const CutSet cs = CutSet::fromYaml(cutsetPath);
  TreeSource tree(treePath);
  PodioSource pod(podioPath);
  long n = pod.entries();
  if (maxEvents > 0) {
    n = std::min(n, maxEvents);
  }
  Comparator c;
  EventData a, b;
  long selDiff = 0, nPass = 0;
  for (long i = 0; i < n; ++i) {
    pod.read(i, b);
    tree.read(b.entry, a);
    const long e = a.entry;
    c.exact("entry", a.entry, b.entry, e);
    c.cmp("beamE", a.beamE, b.beamE, tol, e);
    c.cmp("zRecoMass", a.zRecoMass, b.zRecoMass, 1e-9, e);
    c.exact("nCharged", a.nCharged, b.nCharged, e);
    c.exact("nPhotons", a.nPhotons, b.nPhotons, e);
    c.exact("nCandidates", static_cast<long>(a.candidates.size()), static_cast<long>(b.candidates.size()), e);
    for (std::size_t k = 0; k < std::min(a.candidates.size(), b.candidates.size()); ++k) {
      const auto &x = a.candidates[k], &y = b.candidates[k];
      c.cmp("cand.p", x.p, y.p, tol, e);
      if (x.p > 0) {
        c.cmp("cand.theta", x.theta, y.theta, tol, e);
        c.angle("cand.phi", x.phi, y.phi, tol, e);
      }
      c.exact("cand.id", x.id, y.id, e);
    }
    for (int s = 0; s < 2; ++s) {
      const TauData &x = a.taus[s], &y = b.taus[s];
      const std::string t = "tau.";
      c.exact(t + "recoId", x.recoId, y.recoId, e);
      c.cmp(t + "recoCharge", x.recoCharge, y.recoCharge, 0, e);
      compareKin(c, t + "recoVis", x.recoVis, y.recoVis, tol, e, true);
      // the leading pion is stored as a float PFO
      compareKin(c, t + "recoPion", x.recoPion, y.recoPion, tolPion, e, true);
      c.exact(t + "hasGen", x.hasGen, y.hasGen, e);
      c.exact(t + "genMatched", x.genMatched, y.genMatched, e);
      c.exact(t + "genPdg", x.hasGen ? x.genPdg : -999, y.genPdg, e);
      c.exact(t + "genDecayId", x.hasGen ? x.genDecayId : -999, y.genDecayId, e);
      if (x.hasGen) {
        compareKin(c, t + "genTau", x.genTau, y.genTau, tol, e, false);
        compareKin(c, t + "genVis", x.genVis, y.genVis, tol, e, false);
      }
      c.cmp(t + "genOmega", x.genOmega, y.genOmega, 0, e);
      c.cmp(t + "genWeightP1", x.genWeightP1, y.genWeightP1, 0, e);
      c.cmp(t + "genWeightM1", x.genWeightM1, y.genWeightM1, 0, e);
    }
    // Selection and template record on both inputs
    const SelectionResult sa = cs.select(a), sb = cs.select(b);
    const EventRecord ra = makeRecord(a, sa, cs, sin2eff), rb = makeRecord(b, sb, cs, sin2eff);
    if (sa.levels != sb.levels || sa.channel != sb.channel || sa.pass != sb.pass) {
      ++selDiff;
    }
    nPass += sa.pass;
    if (sa.channel >= 0 && sb.channel >= 0) {
      // omega reco depends on the leading pion, stored as a float PFO (mass rounded to float32):
      // plan §1.3 tolerance for float values, 1e-6 relative
      c.cmp("rec.x", ra.x, rb.x, 1e-6, e);
      c.cmp("rec.y", ra.y, rb.y, tol, e);
      c.cmp("rec.wATauP1", ra.w.aTauP1, rb.w.aTauP1, 1e-9, e);
      c.cmp("rec.wATauM1", ra.w.aTauM1, rb.w.aTauM1, 1e-9, e);
      c.exact("rec.targetSignal", ra.targetSignal, rb.targetSignal, e);
      c.exact("rec.otherSignal", ra.otherSignal, rb.otherSignal, e);
    }
    if (checkSelection) {
      std::uint32_t lv = 0;
      bool ps = false;
      const EventRecord rp = pod.readRecord(i, &lv, &ps);
      if (lv != sb.levels || ps != sb.pass || rp.channel != sb.channel) {
        ++selDiff;
      }
      if (sb.channel >= 0) {
        // same podio input: the Gaudi output must equal the library exactly
        c.cmp("gaudi.x", rb.x, rp.x, 0, e);
        c.cmp("gaudi.y", rb.y, rp.y, 0, e);
        c.cmp("gaudi.wATauP1", rb.w.aTauP1, rp.w.aTauP1, 0, e);
        c.cmp("gaudi.wATauM1", rb.w.aTauM1, rp.w.aTauM1, 0, e);
        c.exact("gaudi.targetSignal", rb.targetSignal, rp.targetSignal, e);
        c.exact("gaudi.otherSignal", rb.otherSignal, rp.otherSignal, e);
      }
    }
  }
  std::printf("Fichero podio %s: %ld eventos comparados (de %ld entradas del árbol), %ld pasan el CutSet\n\n",
              podioPath.c_str(), n, tree.entries(), nPass);
  const bool ok = c.report();
  std::printf("\nDiscrepancias de selección (niveles, canal o paso): %ld\n", selDiff);
  std::printf("%s\n", ok && selDiff == 0 ? "[OK]" : "[FAIL]");
  return ok && selDiff == 0 ? 0 : 1;
}
