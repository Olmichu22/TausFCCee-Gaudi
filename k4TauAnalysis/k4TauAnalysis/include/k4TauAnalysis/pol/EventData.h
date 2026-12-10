#pragma once
// In-memory event model of the polarisation analysis. It is filled either from the podio
// collections (Gaudi algorithm) or from the MDecs trees of the original (validation), so the
// selection, templates and fit run on the same structure in both cases.
#include "TLorentzVector.h"

#include <array>
#include <vector>

namespace tautool::pol {

/// Raw kinematics as stored by the reconstruction: (|p|, theta, phi, E, m).
/// Cuts read the raw values, as the original does; p4() rebuilds the 4-vector like make_p4.
struct Kinematics {
  double p = 0;
  double theta = 0;
  double phi = 0;
  double e = 0;
  double m = 0;
  TLorentzVector p4() const;
};

/// One reconstructed candidate of the event (any id), used for the event-level cuts.
struct Candidate {
  double p = 0;
  double theta = 0;
  double phi = 0;
  int id = -999;
};

/// One tau of the reconstructed pair, with its generator truth when available.
struct TauData {
  // Reconstruction
  int recoId = -999;          // reco decay id: 2 rho, 0 pi, 10 a1, -11 e, -13 mu, -1/-20/-21 invalid
  double recoCharge = -1;     // < 0: tau-
  Kinematics recoVis;
  Kinematics recoPion;        // leading charged pion (hadronic candidates)

  // Generator truth (MC only)
  bool hasGen = false;        // a gen tau is assigned to this hemisphere (|PDG| = 15)
  bool genMatched = false;    // the gen tau is matched to this reco candidate
  int genPdg = 0;             // 15 / -15
  int genDecayId = -999;      // gen decay id: 1 rho, 0 pi, 10 a1, -11 e, -13 mu, ...
  Kinematics genTau;
  Kinematics genVis;
  Kinematics genPion;
  double genOmega = -999;     // stored gen omega (rho)
  double genWeightP1 = 1;     // per-tau gen weights of the producer (used only as fallback)
  double genWeightM1 = 1;
};

struct EventData {
  long entry = -1;
  double beamE = 0;
  double zRecoMass = 0;       // mass of the sum of the two visible taus
  int nCharged = 0;
  int nPhotons = 0;
  std::vector<Candidate> candidates;
  std::array<TauData, 2> taus;  // reconstructed pair proposed by the reconstruction
};

} // namespace tautool::pol
