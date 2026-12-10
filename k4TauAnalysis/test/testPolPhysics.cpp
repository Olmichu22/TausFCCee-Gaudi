// F1 gate: physics functions against the original (validation/reference/physics_table.py).
// Skipped (exit 77) when the reference table has not been generated.
#include "CsvTable.h"
#include "k4TauAnalysis/pol/Physics.h"

#include <cstdio>
#include <iostream>

using namespace tautool::pol;

int main(int argc, char** argv) {
  const std::string path = argc > 1 ? argv[1] : "validation/refdata/physics_table.csv";
  tautool::test::CsvTable t(path);
  if (!t.ok()) {
    std::cout << "reference table not found: " << path << " (skipped)\n";
    return 77;
  }
  constexpr double kSin = 0.2315;
  tautool::test::Comparator cmp(1e-9);
  tautool::test::Comparator stored(1e-4, 1e-6);   // omega recomputed vs the float32 tree branch

  for (std::size_t i = 0; i < t.size(); ++i) {
    auto g = [&](const char* c) { return t.get(i, c); };
    auto p4 = [&](const char* p, const char* th, const char* ph, const char* e) { return makeP4(g(p), g(th), g(ph), g(e)); };
    const int d = static_cast<int>(g("decayID"));
    const int pdg = static_cast<int>(g("tauPDG"));
    const double beamE = g("beamE");
    const auto tau = p4("tau_P", "tau_Theta", "tau_Phi", "tau_E");
    const auto vis = p4("visP", "visTheta", "visPhi", "visE");
    const auto pion = p4("pionP", "pionTheta", "pionPhi", "pionE");

    cmp.check("z", zTauMinus(tau, pdg), g("z"));
    const auto h = hadronicH(vis, tau, d);
    cmp.check("H_had", h ? *h : NAN, g("H_had"));
    cmp.check("H_lep", (d == -11 || d == -13) ? leptonH(vis, beamE) : NAN, g("H_lep"));
    cmp.check("cts", d == 0 ? cosThetaStar(tau, vis) : NAN, g("cts"));
    if (d == 1) {
      const double w = rhoOmegaGen(tau, vis, pion, beamE).omega;
      cmp.check("omega_gen", w, g("omega_gen"));
      stored.check("omega_gen_vs_tree", w, g("omega_stored"));
    }
    const int rid = static_cast<int>(g("recoTauID"));
    if ((rid == 1 || rid == 2) && beamE > 0) {
      const auto r = rhoOmegaReco(p4("recoVisP", "recoVisTheta", "recoVisPhi", "recoVisE"),
                                  p4("recoPionP", "recoPionTheta", "recoPionPhi", "recoPionE"), beamE);
      cmp.check("ct_reco", r.cosTheta, g("ct_reco"));
      cmp.check("cp_reco", r.cosPsi, g("cp_reco"));
      cmp.check("cb_reco", r.cosBeta, g("cb_reco"));
      cmp.check("omega_reco", r.omega, g("omega_reco"));
    }
    double H = 0.0;
    if (d == 1) {
      H = rhoOmegaGen(tau, vis, pion, beamE).omega;
    } else if (d == 0) {
      H = cosThetaStar(tau, vis);
    } else if (d == 10) {
      H = *h;
    } else if (d == -11 || d == -13) {
      H = leptonH(vis, beamE);
    }
    const double Ho = g("H_other");
    cmp.check("w_tau_P1", perTauWeight(tau, H, +1, pdg, kSin), g("w_tau_P1"));
    cmp.check("w_tau_M1", perTauWeight(tau, H, -1, pdg, kSin), g("w_tau_M1"));
    cmp.check("w_joint_P1", jointWeight(tau, H, Ho, +1, pdg, kSin), g("w_joint_P1"));
    cmp.check("w_joint_M1", jointWeight(tau, H, Ho, -1, pdg, kSin), g("w_joint_M1"));
    // Same weight with z taken from the other hemisphere (rows come in pairs: slot 1, slot 2).
    // It is NOT equal to w_joint: the gen taus are not exactly back-to-back (ISR/FSR), so the
    // choice of hemisphere matters and must follow the original (hadronic / dec0 hemisphere).
    const std::size_t o = i ^ 1U;
    const auto tauOther = makeP4(t.get(o, "tau_P"), t.get(o, "tau_Theta"), t.get(o, "tau_Phi"), t.get(o, "tau_E"));
    const int pdgOther = static_cast<int>(t.get(o, "tauPDG"));
    cmp.check("w_joint_other_P1", jointWeight(tauOther, Ho, H, +1, pdgOther, kSin), g("w_joint_other_P1"));
    cmp.check("w_joint_other_M1", jointWeight(tauOther, Ho, H, -1, pdgOther, kSin), g("w_joint_other_M1"));
  }
  std::printf("%-22s %10s %12s\n", "quantity", "n", "max rel diff");
  for (const auto& [name, v] : cmp.maxDiff) {
    std::printf("%-22s %10ld %12.3e\n", name.c_str(), cmp.count[name], v);
  }
  for (const auto& [name, v] : stored.maxDiff) {
    std::printf("%-22s %10ld %12.3e  (tol 1e-4, float32 branch)\n", name.c_str(), stored.count[name], v);
  }
  std::cout << (cmp.failures + stored.failures == 0 ? "PASS" : "FAIL") << " (" << cmp.failures << " + " << stored.failures
            << " failures, tol 1e-9)\n";
  return cmp.failures + stored.failures == 0 ? 0 : 1;
}
