#include "k4TauAnalysis/pol/TreeSource.h"

#include "TBranch.h"
#include "TFile.h"
#include "TTree.h"

#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

namespace tautool::pol {

namespace {
const char* kTauScalars[] = {"P",         "Theta",      "Phi",          "E",           "visP",        "visTheta",
                             "visPhi",    "visE",       "pionP",        "pionTheta",   "pionPhi",     "pionE",
                             "decayID",   "tauPDG",     "genMatched",   "omega",       "weight_P1",   "weight_M1",
                             "recoTauID", "recoCharge", "recoVisP",     "recoVisTheta", "recoVisPhi", "recoVisE",
                             "recoVisM",  "recoPionP",  "recoPionTheta", "recoPionPhi", "recoPionE",  "recoPionM"};
} // namespace

struct TreeSource::Buffers {
  double beamE = 0, zMass = 0, nCharged = 0, nPhotons = 0;
  std::vector<double>*candP = nullptr, *candTheta = nullptr, *candPhi = nullptr, *candID = nullptr;
  std::map<std::string, double> tau[2];
  TBranch* idBranch[2] = {nullptr, nullptr};
};

TreeSource::TreeSource(const std::string& path, const std::string& treeName)
    : m_file(TFile::Open(path.c_str())), m_b(std::make_unique<Buffers>()) {
  if (!m_file || m_file->IsZombie()) {
    throw std::runtime_error("TreeSource: cannot open " + path);
  }
  m_tree = m_file->Get<TTree>(treeName.c_str());
  if (!m_tree) {
    throw std::runtime_error("TreeSource: no tree " + treeName + " in " + path);
  }
  m_tree->SetBranchStatus("*", false);
  auto bind = [&](const std::string& name, void* addr) {
    if (!m_tree->GetBranch(name.c_str())) {
      throw std::runtime_error("TreeSource: missing branch " + name);
    }
    m_tree->SetBranchStatus(name.c_str(), true);
    m_tree->SetBranchAddress(name.c_str(), addr);
  };
  bind("beamE", &m_b->beamE);
  bind("ZMass", &m_b->zMass);
  bind("evt_nCharged", &m_b->nCharged);
  bind("evt_nPhotons", &m_b->nPhotons);
  bind("evt_candP", &m_b->candP);
  bind("evt_candTheta", &m_b->candTheta);
  bind("evt_candPhi", &m_b->candPhi);
  bind("evt_candID", &m_b->candID);
  for (int s = 0; s < 2; ++s) {
    for (const char* k : kTauScalars) {
      m_b->tau[s][k] = 0;
    }
    for (auto& [k, v] : m_b->tau[s]) {
      bind("tau" + std::to_string(s + 1) + "_" + k, &v);
    }
    m_b->idBranch[s] = m_tree->GetBranch(("tau" + std::to_string(s + 1) + "_recoTauID").c_str());
  }
}

TreeSource::~TreeSource() = default;

long TreeSource::entries() const { return m_tree->GetEntries(); }

std::array<int, 2> TreeSource::pairRecoIds(long i) {
  m_b->idBranch[0]->GetEntry(i);
  m_b->idBranch[1]->GetEntry(i);
  return {static_cast<int>(m_b->tau[0]["recoTauID"]), static_cast<int>(m_b->tau[1]["recoTauID"])};
}

bool TreeSource::read(long i, EventData& ev) {
  if (i >= entries() || m_tree->GetEntry(i) <= 0) {
    return false;
  }
  ev.entry = i;
  ev.beamE = m_b->beamE;
  ev.zRecoMass = m_b->zMass;
  ev.nCharged = static_cast<int>(m_b->nCharged);
  ev.nPhotons = static_cast<int>(m_b->nPhotons);
  ev.candidates.clear();
  for (std::size_t k = 0; k < m_b->candP->size(); ++k) {
    ev.candidates.push_back({(*m_b->candP)[k], (*m_b->candTheta)[k], (*m_b->candPhi)[k], static_cast<int>((*m_b->candID)[k])});
  }
  for (int s = 0; s < 2; ++s) {
    auto& b = m_b->tau[s];
    TauData& t = ev.taus[s];
    t.recoId = static_cast<int>(b["recoTauID"]);
    t.recoCharge = b["recoCharge"];
    t.recoVis = {b["recoVisP"], b["recoVisTheta"], b["recoVisPhi"], b["recoVisE"], b["recoVisM"]};
    t.recoPion = {b["recoPionP"], b["recoPionTheta"], b["recoPionPhi"], b["recoPionE"], b["recoPionM"]};
    t.genPdg = static_cast<int>(b["tauPDG"]);
    t.hasGen = std::abs(t.genPdg) == 15;
    t.genMatched = b["genMatched"] >= 0.5;
    t.genDecayId = static_cast<int>(b["decayID"]);
    t.genTau = {b["P"], b["Theta"], b["Phi"], b["E"], 0};
    t.genVis = {b["visP"], b["visTheta"], b["visPhi"], b["visE"], 0};
    t.genPion = {b["pionP"], b["pionTheta"], b["pionPhi"], b["pionE"], 0};
    t.genOmega = b["omega"];
    t.genWeightP1 = b["weight_P1"];
    t.genWeightM1 = b["weight_M1"];
  }
  return true;
}

} // namespace tautool::pol
