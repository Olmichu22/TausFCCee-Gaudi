// PolSelection: polarisation selection (CutSet L0-L4) and template quantities (F1-F3) of one
// event. Reads the input collections of PodioConvert.h and writes one PolEvent per event
// (always, with the cutflow bits) and the selected taus ordered by role. An event with an empty
// PolPairTaus (no pair found by the pair builder) gets a PolEvent with no level passed.
#include "Gaudi/Property.h"
#include "k4FWCore/MetadataUtils.h"
#include "k4FWCore/Transformer.h"

#include "k4TauAnalysis/pol/PodioConvert.h"
#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/Templates.h"

#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <tuple>

using namespace tautool::pol;

struct PolSelection final
    : k4FWCore::MultiTransformer<std::tuple<tautool::PolEventCollection, tautool::PolTauCollection>(
          const edm4hep::EventHeaderCollection&, const tautool::RecoTauCandidateCollection&,
          const tautool::PolTauCollection&, const tautool::PolEventCollection&)> {

  PolSelection(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(name, svcLoc,
                         {KeyValues("EventHeader", {podioio::names::kHeader}),
                          KeyValues("Candidates", {podioio::names::kCandidates}),
                          KeyValues("PairTaus", {podioio::names::kPairTaus}),
                          KeyValues("EventCounts", {podioio::names::kCounts})},
                         {KeyValues("OutputEvents", {podioio::names::kEvents}),
                          KeyValues("OutputSelectedTaus", {podioio::names::kSelected})}) {}

  Gaudi::Property<std::string> m_cutset{this, "CutSet", "", "CutSet YAML (config/polarization/cutsets)"};
  Gaudi::Property<double> m_sin2eff{this, "Sin2Eff", 0.2315, "sin^2(theta_eff) of the SM point of the weights"};
  Gaudi::Property<std::string> m_tag{this, "MetadataTag", "",
                                     "Tag of the metadata parameters (pol.<tag>.selected.<channel>), for one "
                                     "instance per systematic variation; empty: pol.selected.<channel>"};

  StatusCode initialize() override {
    if (auto sc = MultiTransformer::initialize(); sc.isFailure()) {
      return sc;
    }
    if (m_cutset.value().empty()) {
      error() << "CutSet not set" << endmsg;
      return StatusCode::FAILURE;
    }
    m_cs = std::make_unique<CutSet>(CutSet::fromYaml(m_cutset.value()));
    info() << "CutSet " << m_cutset.value() << ":\n" << m_cs->describe() << endmsg;
    return StatusCode::SUCCESS;
  }

  std::tuple<tautool::PolEventCollection, tautool::PolTauCollection>
  operator()(const edm4hep::EventHeaderCollection& header, const tautool::RecoTauCandidateCollection& candidates,
             const tautool::PolTauCollection& pairTaus, const tautool::PolEventCollection& counts) const override {
    if (pairTaus.empty()) {
      // No pair (fewer than two candidates of the pair builder): not an event of the original
      // trees. One PolEvent with no level passed, so that every event has one.
      podioio::OutputCollections out;
      auto e = out.events.create();
      if (counts.size() == 1) {
        e.setBeamEnergy(counts[0].getBeamEnergy());
        e.setNCharged(counts[0].getNCharged());
        e.setNPhotons(counts[0].getNPhotons());
      }
      ++m_noPair;
      return std::make_tuple(std::move(out.events), std::move(out.selected));
    }
    EventData ev;
    podioio::fromPodio(&header, candidates, pairTaus, counts, ev);
    const SelectionResult sel = m_cs->select(ev);
    const EventRecord rec = makeRecord(ev, sel, *m_cs, m_sin2eff);
    podioio::OutputCollections out;
    podioio::fillOutput(ev, sel, rec, *m_cs, candidates, pairTaus, out);
    {
      std::lock_guard<std::mutex> lock(m_mutex);
      m_cutflow.fill(sel);
    }
    if (msgLevel(MSG::DEBUG)) {
      debug() << "entry " << ev.entry << ": channel " << sel.channel << ", levels " << sel.levels << ", pass "
              << sel.pass << endmsg;
    }
    return std::make_tuple(std::move(out.events), std::move(out.selected));
  }

  StatusCode finalize() override {
    info() << "Events without a pair (not counted in the cutflow): " << m_noPair.load() << endmsg;
    info() << "Cutflow:\n" << m_cutflow.table(*m_cs) << endmsg;
    const std::string prefix = m_tag.value().empty() ? "pol." : "pol." + m_tag.value() + ".";
    k4FWCore::putParameter(prefix + "selectionCutset", m_cutset.value(), this);
    for (int ci = 0; ci < static_cast<int>(m_cs->channels().size()); ++ci) {
      k4FWCore::putParameter(prefix + "selected." + m_cs->channels()[ci].name, m_cutflow.count(ci, kL4), this);
    }
    return MultiTransformer::finalize();
  }

private:
  std::unique_ptr<CutSet> m_cs;
  mutable std::mutex m_mutex;
  mutable Cutflow m_cutflow;
  mutable std::atomic<long> m_noPair{0};
};

DECLARE_COMPONENT(PolSelection)
