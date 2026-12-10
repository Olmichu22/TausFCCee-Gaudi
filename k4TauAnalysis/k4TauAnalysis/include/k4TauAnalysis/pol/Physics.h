#pragma once
// Polarisation physics of the tau analysis: port of modules/weightsPol.py and
// modules/optimalVariabRho.py of TausFCCee (Alcaraz 2026 note, equation numbers below).
//
// Four-vectors are TLorentzVector on purpose: the original uses the same class through
// PyROOT, so boosts and angles follow exactly the same arithmetic.
#include "TLorentzVector.h"

#include <optional>

namespace tautool::pol {

inline constexpr double kMTau = 1.7769;   // GeV
inline constexpr double kMRho = 0.77545;  // GeV, rho(770) pole
inline constexpr double kMA1 = 1.2300;    // GeV, a1(1260) pole
inline constexpr double kSin2EffDefault = 0.2312;

/// Hadronic types understood by the spin analysers (gen encoding): pi, rho, a1.
enum class HadType { Pion = 0, Rho = 1, A1 = 10 };

/// TLorentzVector from (|p|, theta, phi, E), as rhoTreeUtils.make_p4.
TLorentzVector makeP4(double p, double theta, double phi, double e);

/// A_l from sin^2(theta_eff): 2 (gV/gA) / (1 + (gV/gA)^2), gV/gA = 1 - 4 sin^2.
double asymmetryFromSin2(double sin2eff);

/// Eq. (3): P(z) of the tau-. z is always cos(theta) of the tau-.
double polarisation(double z, double aTau, double aE);

/// cos(theta) of the tau- from the 4-vector of either hemisphere and its PDG (15 / -15).
double zTauMinus(const TLorentzVector& tau, int tauPdg);

/// Eq. (5) dilution factor alpha_V for a vector of mass mV.
double alphaV(double mV);

/// Eqs. (4)-(6): H_R from the energy fraction (pion, rho with event mass, a1 with pole mass).
/// Returns nullopt for a non-hadronic type, as weightsPol._compute_H returns None.
std::optional<double> hadronicH(const TLorentzVector& meson, const TLorentzVector& tau, int type);

/// Eq. (13), factorised form: H_l(x), x = E_lep / E_beam clamped to [0, 1].
double leptonH(const TLorentzVector& lepton, double beamE);

/// Exact cos(theta*) of the visible system in the tau rest frame (pion, gen level).
double cosThetaStar(const TLorentzVector& tau, const TLorentzVector& vis);

/// Angles and optimal variable of the rho channel.
struct RhoOmega {
  double cosTheta = 0;
  double cosPsi = 0;
  double cosBeta = 0;
  double omega = 0;
};

/// Gen-level omega (optimalVariabRho.wVariab): theta from the boost to the tau rest frame.
RhoOmega rhoOmegaGen(const TLorentzVector& tau, const TLorentzVector& rho, const TLorentzVector& pion,
                     double beamE);

/// Reco-level omega (optimalVariabRho.wVariabRECO): theta from the energy fraction E_rho / E_beam.
RhoOmega rhoOmegaReco(const TLorentzVector& rho, const TLorentzVector& pion, double beamE);

/// Per-tau weight from a spin analyser H: (1 + P_new H) / (1 + P_SM H) (weightsPol.newAtauFromH).
double perTauWeight(const TLorentzVector& tau, double h, double newATau, int tauPdg,
                    double sin2eff = kSin2EffDefault);

/// Joint two-tau weight (weightsPol.newAtauJoint):
/// [1 + P_new (H + H') + H H'] / [1 + P_SM (H + H') + H H'], z from (tau, tauPdg).
double jointWeight(const TLorentzVector& tau, double h, double hOther, double newATau, int tauPdg,
                   double sin2eff = kSin2EffDefault);

} // namespace tautool::pol
