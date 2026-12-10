#pragma once
// Fit steps F1-F4 (design doc §3): observable, signed angle, weights, truth category and 2D
// templates (observable x cos theta), written in the format of makeCosBins_MDecs (BINED).
#include "k4TauAnalysis/pol/EventData.h"
#include "k4TauAnalysis/pol/Selection.h"

#include "TH2D.h"

#include <memory>
#include <string>
#include <vector>

namespace tautool::pol {

// ── Per-tau and per-event quantities ─────────────────────────────────────────
/// F1: reco observable. omega reco for a reco rho (id 1 or 2), x = 2 E_vis / E_beam - 1 otherwise.
double recoObservable(const TauData& tau, double beamE);
/// F2: z of the tau- at reco level: cos(theta_vis) times +1 for a tau- (charge < 0), -1 otherwise.
double signedCosTheta(const TauData& tau);
/// Gen spin analyser of the joint weight (_get_H_for_joint with omega and cos(theta*) for the pion).
double genSpinAnalyser(const TauData& tau, double beamE);

/// F3: joint gen weights that move the sample to A_tau = +1 / -1 (original names weight_corr_P1/M1).
/// target is the hemisphere of the fitted tau (dec0), other its partner (dec1).
struct ATauWeights {
  double aTauP1 = 1;  // A_tau = +1: fills the P_tau = -1 template
  double aTauM1 = 1;  // A_tau = -1: fills the P_tau = +1 template
};
ATauWeights jointGenWeights(const TauData& target, const TauData& other, double beamE, double sin2eff);

/// Truth of a tau in a role: gen-matched and with the gen decay of the role.
bool isRoleSignal(const TauData& tau, const Role& role);

/// Everything the templates need from one selected event.
struct EventRecord {
  long entry = -1;
  int channel = -1;
  double x = 0;  // observable of the target tau
  double y = 0;  // signed cos theta of the target tau
  ATauWeights w;
  bool targetSignal = false;
  bool otherSignal = false;
};
EventRecord makeRecord(const EventData& ev, const SelectionResult& sel, const CutSet& cs, double sin2eff);

// ── Templates ────────────────────────────────────────────────────────────────
/// Signal definition (makeCosBins --bg-def).
///   ss       : signal = both taus correct; migrations = everything else
///   sa       : signal = both taus correct; migrations = target wrong (target-correct with a
///              wrong partner is dropped)
///   rho_only : signal = target correct, whatever the partner; migrations = target wrong
enum class BgDef { SS, SA, TargetOnly };
BgDef bgDefFromString(const std::string& s);

struct TemplateConfig {
  int nX = 100;
  double xLo = -1, xHi = 1;
  int nY = 20;
  double yLo = -1, yHi = 1;
  int rebin = 1;  // makeCosBins writes 100 bins; the fit rebins (fitPolAssym rebin=2)
  BgDef bgDef = BgDef::TargetOnly;
  double sin2eff = 0.2315;
};

/// Raw (unnormalised) 2D histograms of one sample.
class SampleHistograms {
public:
  SampleHistograms(const std::string& name, const TemplateConfig& cfg);
  void fill(const EventRecord& r);
  void add(const SampleHistograms& o);
  TH2D all;         // every selected event
  TH2D signal;      // signal (bgDef), nominal weight
  TH2D signalPtauP1;  // signal weighted to A_tau = -1  (P_tau = +1 template)
  TH2D signalPtauM1;  // signal weighted to A_tau = +1  (P_tau = -1 template)
  TH2D dropped;     // events neither signal nor migration (only for bgDef sa)

private:
  BgDef m_bgDef;
};

struct ExternalBackground {
  std::string tag;  // Zqq, Bhabha, Zee
  const SampleHistograms* hists;
  double weight;    // L sigma / N
};

/// Writes the BINED file read by fitPolAssym: histo_{SIGNAL,SIGNAL_P1,SIGNAL_M1,BG_migrations,
/// BG_<tag>,BG}_{b,full}, one projection per cos(theta) bin, rebinned and normalised.
void writeBined(const std::string& path, const SampleHistograms& signal, double signalWeight,
                const std::vector<ExternalBackground>& external, const TemplateConfig& cfg);

} // namespace tautool::pol
