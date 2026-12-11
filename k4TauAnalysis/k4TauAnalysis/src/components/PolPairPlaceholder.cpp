// PolPairPlaceholder: TEST FIXTURE, not the pair builder of the analysis.
//
// It only exists to run the full chain of runPolFromReco.py (PolSelection per variation,
// metadata, polTemplates --podio-events) before the real pair builder exists. It takes the two
// highest-|p| reco candidates, orders them by energy (higher first) and writes them as the
// PolPairTaus of the event, WITHOUT gen taus (no matching: every event is background for the
// templates). Fewer than two candidates -> empty PolPairTaus.
//
// The real pair builder (reco filter, leptons, gen matching and the truth fields) is specified
// in docs/polarization_reco_contract.md and is part of the reconstruction.
#include "k4FWCore/Transformer.h"

#include "TauTool/GenTauCandidateCollection.h"
#include "TauTool/PolTauCollection.h"
#include "TauTool/RecoTauCandidateCollection.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

struct PolPairPlaceholder final
    : k4FWCore::Transformer<tautool::PolTauCollection(const tautool::RecoTauCandidateCollection&,
                                                      const tautool::GenTauCandidateCollection&)> {

  PolPairPlaceholder(const std::string& name, ISvcLocator* svcLoc)
      : Transformer(name, svcLoc,
                    {KeyValues("Candidates", {"RecoTauCandidates"}), KeyValues("GenTaus", {"GenTauCandidates"})},
                    {KeyValues("OutputPairTaus", {"PolPairTaus"})}) {}

  StatusCode initialize() override {
    warning() << "PolPairPlaceholder is a test fixture: pair = two leading-|p| candidates, no gen matching" << endmsg;
    return Transformer::initialize();
  }

  tautool::PolTauCollection operator()(const tautool::RecoTauCandidateCollection& cands,
                                       const tautool::GenTauCandidateCollection&) const override {
    tautool::PolTauCollection out;
    if (cands.size() < 2) {
      return out;
    }
    auto pmag = [&](std::size_t i) {
      const auto& m = cands[i].getMomentum();
      return std::sqrt(m.x * m.x + m.y * m.y + m.z * m.z);
    };
    std::vector<std::size_t> idx(cands.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return pmag(a) > pmag(b); });
    auto energy = [&](std::size_t i) {
      const double p = pmag(i), m = cands[i].getMass();
      return std::sqrt(p * p + m * m);
    };
    std::size_t first = idx[0], second = idx[1];
    if (energy(second) > energy(first)) {
      std::swap(first, second);
    }
    for (const std::size_t i : {first, second}) {
      auto t = out.create();
      t.setReco(cands[i]);
    }
    return out;
  }
};

DECLARE_COMPONENT(PolPairPlaceholder)
