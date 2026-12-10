#include "k4TauAnalysis/pol/Templates.h"
#include "k4TauAnalysis/pol/Physics.h"

#include "TFile.h"
#include "TH1D.h"

#include <cmath>
#include <stdexcept>

namespace tautool::pol {

double recoObservable(const TauData& tau, double beamE) {
  if (tau.recoId == 1 || tau.recoId == 2) {
    if (beamE <= 0) {
      return -999.0;
    }
    return rhoOmegaReco(tau.recoVis.p4(), tau.recoPion.p4(), beamE).omega;
  }
  return beamE != 0 ? 2.0 * tau.recoVis.e / beamE - 1.0 : 0.0;
}

double signedCosTheta(const TauData& tau) { return (tau.recoCharge < 0 ? 1.0 : -1.0) * std::cos(tau.recoVis.theta); }

namespace {
bool isHad(int d) { return d == 0 || d == 1 || d == 10; }
bool isLep(int d) { return d == -11 || d == -13; }
} // namespace

double genSpinAnalyser(const TauData& tau, double beamE) {
  const int d = tau.genDecayId;
  if (d == 1) {
    return tau.genOmega;
  }
  if (isHad(d)) {
    const TLorentzVector t = tau.genTau.p4(), v = tau.genVis.p4();
    if (d == 0) {
      return cosThetaStar(t, v);
    }
    return hadronicH(v, t, d).value_or(0.0);
  }
  if (isLep(d)) {
    return leptonH(tau.genVis.p4(), beamE);
  }
  return 0.0;
}

ATauWeights jointGenWeights(const TauData& t0, const TauData& t1, double beamE, double sin2eff) {
  const int d0 = t0.genDecayId, d1 = t1.genDecayId;
  ATauWeights w;
  // Without a gen tau in both hemispheres there is no z: product of the per-tau weights of the
  // producer, as the original (also for decays without spin analyser).
  const bool hasGen = t0.hasGen && t1.hasGen;
  if (hasGen && isHad(d0) && (isHad(d1) || isLep(d1))) {
    const double h0 = genSpinAnalyser(t0, beamE), h1 = genSpinAnalyser(t1, beamE);
    w.aTauP1 = jointWeight(t0.genTau.p4(), h0, h1, +1.0, t0.genPdg, sin2eff);
    w.aTauM1 = jointWeight(t0.genTau.p4(), h0, h1, -1.0, t0.genPdg, sin2eff);
  } else if (hasGen && isLep(d0) && isHad(d1)) {
    const double h0 = genSpinAnalyser(t0, beamE), h1 = genSpinAnalyser(t1, beamE);
    w.aTauP1 = jointWeight(t1.genTau.p4(), h1, h0, +1.0, t1.genPdg, sin2eff);
    w.aTauM1 = jointWeight(t1.genTau.p4(), h1, h0, -1.0, t1.genPdg, sin2eff);
  } else if (hasGen && isLep(d0) && isLep(d1)) {
    const double h0 = genSpinAnalyser(t0, beamE), h1 = genSpinAnalyser(t1, beamE);
    w.aTauP1 = jointWeight(t0.genTau.p4(), h0, h1, +1.0, t0.genPdg, sin2eff);
    w.aTauM1 = jointWeight(t0.genTau.p4(), h0, h1, -1.0, t0.genPdg, sin2eff);
  } else {
    w.aTauP1 = t0.genWeightP1 * t1.genWeightP1;
    w.aTauM1 = t0.genWeightM1 * t1.genWeightM1;
  }
  return w;
}

bool isRoleSignal(const TauData& tau, const Role& role) { return tau.genMatched && tau.genDecayId == role.genId; }

EventRecord makeRecord(const EventData& ev, const SelectionResult& sel, const CutSet& cs, double sin2eff) {
  EventRecord r;
  r.entry = ev.entry;
  r.channel = sel.channel;
  if (sel.channel < 0) {
    return r;
  }
  const Channel& ch = cs.channels()[sel.channel];
  const TauData& target = ev.taus[sel.tauOfRole[0]];
  const TauData& other = ev.taus[sel.tauOfRole[1]];
  r.x = recoObservable(target, ev.beamE);
  r.y = signedCosTheta(target);
  r.w = jointGenWeights(target, other, ev.beamE, sin2eff);
  r.targetSignal = isRoleSignal(target, ch.roles[0]);
  r.otherSignal = isRoleSignal(other, ch.roles[1]);
  return r;
}

BgDef bgDefFromString(const std::string& s) {
  if (s == "ss") {
    return BgDef::SS;
  }
  if (s == "sa") {
    return BgDef::SA;
  }
  if (s == "rho_only" || s == "target_only") {
    return BgDef::TargetOnly;
  }
  throw std::invalid_argument("unknown bg_def " + s);
}

SampleHistograms::SampleHistograms(const std::string& name, const TemplateConfig& c)
    : all((name + "_all").c_str(), "", c.nX, c.xLo, c.xHi, c.nY, c.yLo, c.yHi),
      signal((name + "_sig").c_str(), "", c.nX, c.xLo, c.xHi, c.nY, c.yLo, c.yHi),
      signalPtauP1((name + "_sigPtauP1").c_str(), "", c.nX, c.xLo, c.xHi, c.nY, c.yLo, c.yHi),
      signalPtauM1((name + "_sigPtauM1").c_str(), "", c.nX, c.xLo, c.xHi, c.nY, c.yLo, c.yHi),
      dropped((name + "_dropped").c_str(), "", c.nX, c.xLo, c.xHi, c.nY, c.yLo, c.yHi), m_bgDef(c.bgDef) {
  for (TH2D* h : {&all, &signal, &signalPtauP1, &signalPtauM1, &dropped}) {
    h->SetDirectory(nullptr);
    h->Sumw2();
  }
}

void SampleHistograms::fill(const EventRecord& r) {
  all.Fill(r.x, r.y);
  bool isSignal = false;
  bool isDropped = false;
  switch (m_bgDef) {
  case BgDef::SS:
    isSignal = r.targetSignal && r.otherSignal;
    break;
  case BgDef::SA:
    isSignal = r.targetSignal && r.otherSignal;
    isDropped = r.targetSignal && !r.otherSignal;
    break;
  case BgDef::TargetOnly:
    isSignal = r.targetSignal;
    break;
  }
  if (isSignal) {
    signal.Fill(r.x, r.y);
    signalPtauP1.Fill(r.x, r.y, r.w.aTauM1);
    signalPtauM1.Fill(r.x, r.y, r.w.aTauP1);
  }
  if (isDropped) {
    dropped.Fill(r.x, r.y);
  }
}

void SampleHistograms::add(const SampleHistograms& o) {
  all.Add(&o.all);
  signal.Add(&o.signal);
  signalPtauP1.Add(&o.signalPtauP1);
  signalPtauM1.Add(&o.signalPtauM1);
  dropped.Add(&o.dropped);
}

void writeBined(const std::string& path, const SampleHistograms& sig, double wSig,
                const std::vector<ExternalBackground>& external, const TemplateConfig& cfg) {
  TFile out(path.c_str(), "RECREATE");
  if (out.IsZombie()) {
    throw std::runtime_error("cannot write " + path);
  }
  // Migrations = all - signal - dropped
  TH2D mig(sig.all);
  mig.SetName("_mig");
  mig.SetDirectory(nullptr);
  mig.Add(&sig.signal, -1.0);
  mig.Add(&sig.dropped, -1.0);

  auto proj = [&](const TH2D& h2, const std::string& name, int lo, int hi, double scale) {
    TH1D* h = h2.ProjectionX(name.c_str(), lo, hi);
    h->SetDirectory(nullptr);
    if (cfg.rebin > 1) {
      h->Rebin(cfg.rebin);
    }
    h->Scale(scale);
    return h;
  };
  auto writeBin = [&](const std::string& sfx, int lo, int hi) {
    out.cd();
    for (auto [h2, key] : {std::pair{&sig.signal, "SIGNAL"}, {&sig.signalPtauP1, "SIGNAL_P1"}, {&sig.signalPtauM1, "SIGNAL_M1"}}) {
      TH1D* h = proj(*h2, "histo_" + std::string(key) + "_" + sfx, lo, hi, wSig);
      h->Write();
      delete h;
    }
    TH1D* hMig = proj(mig, "histo_BG_migrations_" + sfx, lo, hi, wSig);
    hMig->Write();
    TH1D* hTot = static_cast<TH1D*>(hMig->Clone(("histo_BG_" + sfx).c_str()));
    for (const auto& e : external) {
      TH1D* h = proj(e.hists->all, "histo_BG_" + e.tag + "_" + sfx, lo, hi, e.weight);
      h->Write();
      hTot->Add(h);
      delete h;
    }
    hTot->Write();
    delete hTot;
    delete hMig;
  };
  for (int b = 0; b < cfg.nY; ++b) {
    writeBin(std::to_string(b), b + 1, b + 1);
  }
  writeBin("full", 1, cfg.nY);
  out.Close();
}

} // namespace tautool::pol
