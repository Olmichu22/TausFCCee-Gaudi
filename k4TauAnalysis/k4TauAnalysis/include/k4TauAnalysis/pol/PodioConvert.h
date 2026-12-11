#pragma once
// Conversion between the podio collections of the polarisation analysis and the in-memory
// EventData / EventRecord. The same functions are used by the importer of the MDecs trees
// (EventData -> podio), by the Gaudi algorithm PolSelection (podio -> EventData) and by the
// sample-level executables that read the PolEvent output (podio -> EventRecord).
//
// Input collections of PolSelection (written by the reco chain, or by polImportMDecsTree):
//   EventHeader          edm4hep::EventHeader       eventNumber = entry of the original tree
//   RecoTauCandidates    tautool::RecoTauCandidate  every candidate of the event (L0 runs on them)
//   PolPairTaus          tautool::PolTau            the two taus of the reco pair, by hemisphere,
//                                                   with relations to:
//     PolPairRecoTaus    tautool::RecoTauCandidate    the reco candidate
//     PolPairLeadingPions edm4hep::ReconstructedParticle  its leading pion
//     PolPairGenTaus     tautool::GenTauCandidate     the gen tau of the hemisphere (MC only)
//   PolEventCounts       tautool::PolEvent          beam energy, N_ch and N_gamma (PolEventCounter)
// Output of PolSelection:
//   PolEvents            tautool::PolEvent          selection summary, one per event
//   PolSelectedTaus      tautool::PolTau            the selected taus, ordered by role
#include "k4TauAnalysis/pol/EventData.h"
#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/Templates.h"

#include "TauTool/GenTauCandidateCollection.h"
#include "TauTool/PolEventCollection.h"
#include "TauTool/PolTauCollection.h"
#include "TauTool/RecoTauCandidateCollection.h"
#include "edm4hep/EventHeaderCollection.h"
#include "edm4hep/ReconstructedParticleCollection.h"

namespace tautool::pol::podioio {

/// Default collection names.
namespace names {
inline constexpr const char* kHeader = "EventHeader";
inline constexpr const char* kCandidates = "RecoTauCandidates";
inline constexpr const char* kPairTaus = "PolPairTaus";
inline constexpr const char* kPairReco = "PolPairRecoTaus";
inline constexpr const char* kPairPions = "PolPairLeadingPions";
inline constexpr const char* kPairGen = "PolPairGenTaus";
inline constexpr const char* kCounts = "PolEventCounts";
inline constexpr const char* kEvents = "PolEvents";
inline constexpr const char* kSelected = "PolSelectedTaus";
} // namespace names

/// Reco id of the original (2 rho, 0 pi, 10 a1, -11 e, -13 mu, -1/-20/-21 invalid) <->
/// RecoTauCandidate. The original id is the photon-counting mode, so it is stored as
/// photonDecayMode and decayMode gets the pi0 encoding (leptons and invalid ids unchanged).
int recoIdFromCandidate(const tautool::RecoTauCandidate& c);
void setRecoId(tautool::MutableRecoTauCandidate& c, int id);

/// Collections the importer writes for one event.
struct InputCollections {
  edm4hep::EventHeaderCollection header;
  tautool::RecoTauCandidateCollection candidates;
  tautool::PolTauCollection pairTaus;
  tautool::RecoTauCandidateCollection pairReco;
  edm4hep::ReconstructedParticleCollection pairPions;
  tautool::GenTauCandidateCollection pairGen;
  tautool::PolEventCollection counts;
};

/// EventData -> input collections. The truth needed by the weights travels in PolTau:
/// genMatched, the per-tau fallback weights and spinAnalyser (the stored gen omega for a rho).
InputCollections toPodio(const EventData& ev);

/// Input collections -> EventData (inverse of toPodio, up to the precision of the stored
/// types). zRecoMass is recomputed from the pair, entry is the eventNumber of the header.
void fromPodio(const edm4hep::EventHeaderCollection* header, const tautool::RecoTauCandidateCollection& candidates,
               const tautool::PolTauCollection& pairTaus, const tautool::PolEventCollection& counts, EventData& ev);

/// Selection output of one event (PolSelection).
struct OutputCollections {
  tautool::PolEventCollection events;
  tautool::PolTauCollection selected;
};

/// Fills the PolEvent / PolTau output from the selection of ev. The pool relations point to
/// candidates, the selected taus are clones of pairTaus with role, observable and angle set.
void fillOutput(const EventData& ev, const SelectionResult& sel, const EventRecord& rec, const CutSet& cs,
                const tautool::RecoTauCandidateCollection& candidates, const tautool::PolTauCollection& pairTaus,
                OutputCollections& out);

/// PolEvent (+ its selected taus) -> EventRecord, as makeRecord would give it.
EventRecord recordFromPodio(const tautool::PolEvent& e, long entry);

} // namespace tautool::pol::podioio
