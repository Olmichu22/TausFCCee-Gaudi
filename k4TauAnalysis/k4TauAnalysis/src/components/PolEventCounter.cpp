// PolEventCounter: event quantities of the polarisation selection that need the PFOs, with the
// definitions of the original (analysisRHOTree_MDecs_parallel.py):
//   nCharged   = pi+- constituents (|PDG| = 211) summed over every reco tau candidate
//   nPhotons   = photon PFOs (|PDG| = 22) of the event
//   beamEnergy = energy of the first MCParticle (MC), or the BeamEnergy property if > 0
// Writes one PolEvent with only these members set (PolSelection completes the rest).
#include "Gaudi/Property.h"
#include "k4FWCore/Transformer.h"

#include "TauTool/PolEventCollection.h"
#include "TauTool/RecoTauCandidateCollection.h"
#include "edm4hep/MCParticleCollection.h"
#include "edm4hep/ReconstructedParticleCollection.h"

#include <cstdlib>
#include <string>

struct PolEventCounter final
    : k4FWCore::Transformer<tautool::PolEventCollection(const edm4hep::ReconstructedParticleCollection&,
                                                        const tautool::RecoTauCandidateCollection&,
                                                        const edm4hep::MCParticleCollection&)> {

  PolEventCounter(const std::string& name, ISvcLocator* svcLoc)
      : Transformer(name, svcLoc,
                    {KeyValues("PFOs", {"PandoraPFOs"}), KeyValues("Candidates", {"RecoTauCandidates"}),
                     KeyValues("MCParticles", {"MCParticles"})},
                    {KeyValues("OutputCollection", {"PolEventCounts"})}) {}

  Gaudi::Property<double> m_beamEnergy{this, "BeamEnergy", -1.0,
                                       "Beam energy [GeV]; <= 0 takes the energy of the first MCParticle"};

  tautool::PolEventCollection operator()(const edm4hep::ReconstructedParticleCollection& pfos,
                                         const tautool::RecoTauCandidateCollection& candidates,
                                         const edm4hep::MCParticleCollection& mc) const override {
    int nCharged = 0, nPhotons = 0;
    for (const auto& c : candidates) {
      for (const auto& p : c.getConstituents()) {
        nCharged += std::abs(p.getPDG()) == 211;
      }
    }
    for (const auto& p : pfos) {
      nPhotons += std::abs(p.getPDG()) == 22;
    }
    double beamE = m_beamEnergy.value();
    if (beamE <= 0) {
      beamE = mc.empty() ? 0.0 : mc[0].getEnergy();
    }
    tautool::PolEventCollection out;
    auto e = out.create();
    e.setBeamEnergy(beamE);
    e.setNCharged(nCharged);
    e.setNPhotons(nPhotons);
    return out;
  }
};

DECLARE_COMPONENT(PolEventCounter)
