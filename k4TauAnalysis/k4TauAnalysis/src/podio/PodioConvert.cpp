#include "k4TauAnalysis/pol/PodioConvert.h"
#include "k4TauAnalysis/pol/Physics.h"

#include <cmath>
#include <stdexcept>

namespace tautool::pol::podioio {

namespace {
constexpr int kNoGen = -999;  // value of the gen fields of TreeSource when there is no gen tau

// Photon-counting mode -> pi0 mode (tautool::reco::toPi0DecayMode)
int toPi0Mode(int photonMode) {
  if (photonMode < 0) {
    return photonMode;
  }
  if (photonMode < 10) {
    return (photonMode + 1) / 2;
  }
  return 10 + ((photonMode - 10) + 1) / 2;
}

template <class V> V momentum(const Kinematics& k) {
  const double st = std::sin(k.theta);
  return V{k.p * st * std::cos(k.phi), k.p * st * std::sin(k.phi), k.p * std::cos(k.theta)};
}

// (|p|, theta, phi) as TVector3 gives them
template <class V> void fromMomentum(const V& v, double& p, double& theta, double& phi) {
  const double x = v.x, y = v.y, z = v.z;
  p = std::sqrt(x * x + y * y + z * z);
  theta = (x == 0 && y == 0 && z == 0) ? 0.0 : std::atan2(std::sqrt(x * x + y * y), z);
  phi = (x == 0 && y == 0) ? 0.0 : std::atan2(y, x);
}

// Kinematics from momentum and mass; E = sqrt(p^2 + m^2), as the original trees store it
template <class V> Kinematics kinematics(const V& v, double m) {
  Kinematics k;
  fromMomentum(v, k.p, k.theta, k.phi);
  k.m = m;
  k.e = std::sqrt(k.p * k.p + m * m);
  return k;
}

double massOf(const Kinematics& k) { return std::sqrt(std::max(0.0, k.e * k.e - k.p * k.p)); }
} // namespace

int recoIdFromCandidate(const tautool::RecoTauCandidate& c) { return c.getPhotonDecayMode(); }

void setRecoId(tautool::MutableRecoTauCandidate& c, int id) {
  c.setPhotonDecayMode(id);
  c.setDecayMode(toPi0Mode(id));
}

InputCollections toPodio(const EventData& ev) {
  InputCollections out;
  auto h = out.header.create();
  h.setEventNumber(static_cast<std::uint64_t>(ev.entry));

  for (const auto& c : ev.candidates) {
    auto rc = out.candidates.create();
    setRecoId(rc, c.id);
    rc.setMomentum(momentum<edm4hep::Vector3d>({c.p, c.theta, c.phi, 0, 0}));
    rc.setMass(0);
  }

  auto counts = out.counts.create();
  counts.setBeamEnergy(ev.beamE);
  counts.setNCharged(ev.nCharged);
  counts.setNPhotons(ev.nPhotons);

  for (const auto& t : ev.taus) {
    auto reco = out.pairReco.create();
    setRecoId(reco, t.recoId);
    reco.setCharge(static_cast<int>(std::lround(t.recoCharge)));
    reco.setMomentum(momentum<edm4hep::Vector3d>(t.recoVis));
    reco.setMass(t.recoVis.m);

    // The leading pion is a PFO: float momentum and mass (the original values are float)
    auto pion = out.pairPions.create();
    pion.setMomentum(momentum<edm4hep::Vector3f>(t.recoPion));
    pion.setMass(static_cast<float>(t.recoPion.m));
    pion.setEnergy(static_cast<float>(t.recoPion.e));
    pion.setCharge(static_cast<float>(t.recoCharge < 0 ? -1 : 1));
    pion.setPDG(t.recoCharge < 0 ? -211 : 211);
    reco.setLeadingPion(pion);

    auto pt = out.pairTaus.create();
    pt.setReco(reco);
    pt.setGenMatched(t.genMatched);
    pt.setPerTauWeightATauP1(t.genWeightP1);
    pt.setPerTauWeightATauM1(t.genWeightM1);
    pt.setSpinAnalyser(t.genOmega);
    if (t.hasGen) {
      auto gen = out.pairGen.create();
      gen.setDecayMode(t.genDecayId);
      gen.setCharge(t.genPdg > 0 ? -1 : 1);
      gen.setGenMomentum(momentum<edm4hep::Vector3d>(t.genTau));
      gen.setGenMass(massOf(t.genTau));
      gen.setVisMomentum(momentum<edm4hep::Vector3d>(t.genVis));
      gen.setVisMass(massOf(t.genVis));
      pt.setGen(gen);
    }
  }
  return out;
}

void fromPodio(const edm4hep::EventHeaderCollection* header, const tautool::RecoTauCandidateCollection& candidates,
               const tautool::PolTauCollection& pairTaus, const tautool::PolEventCollection& counts, EventData& ev) {
  if (pairTaus.size() != 2) {
    throw std::runtime_error("PolPairTaus: expected 2 taus, got " + std::to_string(pairTaus.size()));
  }
  if (counts.size() != 1) {
    throw std::runtime_error("PolEventCounts: expected 1 element, got " + std::to_string(counts.size()));
  }
  ev.entry = (header && !header->empty()) ? static_cast<long>((*header)[0].getEventNumber()) : -1;
  ev.beamE = counts[0].getBeamEnergy();
  ev.nCharged = counts[0].getNCharged();
  ev.nPhotons = counts[0].getNPhotons();

  ev.candidates.clear();
  ev.candidates.reserve(candidates.size());
  for (const auto& c : candidates) {
    Candidate cand;
    fromMomentum(c.getMomentum(), cand.p, cand.theta, cand.phi);
    cand.id = recoIdFromCandidate(c);
    ev.candidates.push_back(cand);
  }

  for (int s = 0; s < 2; ++s) {
    const auto pt = pairTaus[s];
    TauData& t = ev.taus[s];
    t = TauData{};
    const auto reco = pt.getReco();
    if (!reco.isAvailable()) {
      throw std::runtime_error("PolPairTaus without reco candidate");
    }
    t.recoId = recoIdFromCandidate(reco);
    t.recoCharge = reco.getCharge();
    t.recoVis = kinematics(reco.getMomentum(), reco.getMass());
    const auto pion = reco.getLeadingPion();
    if (pion.isAvailable()) {
      t.recoPion = kinematics(pion.getMomentum(), static_cast<double>(pion.getMass()));
    }
    t.genMatched = pt.getGenMatched();
    t.genWeightP1 = pt.getPerTauWeightATauP1();
    t.genWeightM1 = pt.getPerTauWeightATauM1();
    t.genOmega = pt.getSpinAnalyser();
    const auto gen = pt.getGen();
    t.hasGen = gen.isAvailable();
    if (t.hasGen) {
      t.genPdg = gen.getCharge() < 0 ? 15 : -15;
      t.genDecayId = gen.getDecayMode();
      t.genTau = kinematics(gen.getGenMomentum(), gen.getGenMass());
      t.genVis = kinematics(gen.getVisMomentum(), gen.getVisMass());
      t.genTau.m = 0;  // as TreeSource: only E enters
      t.genVis.m = 0;
    } else {
      t.genPdg = kNoGen;
      t.genDecayId = kNoGen;
    }
  }
  ev.zRecoMass = (ev.taus[0].recoVis.p4() + ev.taus[1].recoVis.p4()).M();
}

void fillOutput(const EventData& ev, const SelectionResult& sel, const EventRecord& rec, const CutSet& cs,
                const tautool::RecoTauCandidateCollection& candidates, const tautool::PolTauCollection& pairTaus,
                OutputCollections& out) {
  auto e = out.events.create();
  e.setChannel(sel.channel);
  e.setCutflow(sel.levels);
  e.setPassed(sel.pass);
  e.setBeamEnergy(ev.beamE);
  e.setNCharged(ev.nCharged);
  e.setNPhotons(ev.nPhotons);
  for (const int k : cs.pool(ev)) {
    e.addToPool(candidates[k]);
  }
  if (sel.channel < 0) {
    return;
  }
  const bool mc = ev.taus[0].hasGen || ev.taus[1].hasGen;
  e.setTruthCategory(mc ? (rec.targetSignal ? 1 : 0) | (rec.otherSignal ? 2 : 0) : -1);
  e.setWeightPtauP1(rec.w.aTauM1);
  e.setWeightPtauM1(rec.w.aTauP1);
  for (int role = 0; role < 2; ++role) {
    const int s = sel.tauOfRole[role];
    auto t = pairTaus[s].clone();
    t.setRole(role);
    if (role == 0) {
      t.setObservable(rec.x);
      t.setSignedCosTheta(rec.y);
    } else {
      t.setObservable(recoObservable(ev.taus[s], ev.beamE));
      t.setSignedCosTheta(signedCosTheta(ev.taus[s]));
    }
    out.selected.push_back(t);
    e.addToSelected(t);
  }
}

EventRecord recordFromPodio(const tautool::PolEvent& e, long entry) {
  EventRecord r;
  r.entry = entry;
  r.channel = e.getChannel();
  if (r.channel < 0) {
    return r;
  }
  const auto sel = e.getSelected();
  if (sel.size() < 1) {
    throw std::runtime_error("PolEvent with a channel and no selected taus");
  }
  r.x = sel[0].getObservable();
  r.y = sel[0].getSignedCosTheta();
  r.w.aTauP1 = e.getWeightPtauM1();
  r.w.aTauM1 = e.getWeightPtauP1();
  const int cat = e.getTruthCategory();
  r.targetSignal = cat >= 0 && (cat & 1);
  r.otherSignal = cat >= 0 && (cat & 2);
  return r;
}

} // namespace tautool::pol::podioio
