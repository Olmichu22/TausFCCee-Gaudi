#include "k4TauAnalysis/pol/Physics.h"

#include "TVector3.h"

#include <algorithm>
#include <cmath>

namespace tautool::pol {

TLorentzVector makeP4(double p, double theta, double phi, double e) {
  TLorentzVector v;
  v.SetPxPyPzE(p * std::sin(theta) * std::cos(phi), p * std::sin(theta) * std::sin(phi), p * std::cos(theta), e);
  return v;
}

double asymmetryFromSin2(double sin2eff) {
  const double r = 1 - 4 * sin2eff;
  return 2 * r / (1 + r * r);
}

double polarisation(double z, double aTau, double aE) {
  const double c2 = z * z;
  const double denom = (1 + c2) + 2 * aE * aTau * z;
  if (std::abs(denom) < 1e-12) {
    return 0.0;
  }
  return -(aTau * (1 + c2) + 2 * aE * z) / denom;
}

double zTauMinus(const TLorentzVector& tau, int tauPdg) { return (tauPdg == 15 ? 1.0 : -1.0) * std::cos(tau.Theta()); }

double alphaV(double mV) { return (kMTau * kMTau - 2 * mV * mV) / (kMTau * kMTau + 2 * mV * mV); }

std::optional<double> hadronicH(const TLorentzVector& meson, const TLorentzVector& tau, int type) {
  if (type != 0 && type != 1 && type != 10) {
    return std::nullopt;
  }
  const double m = meson.M();
  const double xi = m * m / (kMTau * kMTau);
  if (tau.E() < 1e-9 || std::abs(1 - xi) < 1e-9) {
    return 0.0;
  }
  const double x = meson.E() / tau.E();
  const double zR = std::max(-1.0, std::min(1.0, (2 * x - 1 - xi) / (1 - xi)));
  if (type == 0) {
    return zR;
  }
  if (type == 1) {
    return alphaV(m) * zR;
  }
  return alphaV(kMA1) * zR;
}

double leptonH(const TLorentzVector& lepton, double beamE) {
  if (beamE <= 0) {
    return 0.0;
  }
  const double x = std::max(0.0, std::min(1.0, lepton.E() / beamE));
  const double denom = 5 + 5 * x - 4 * x * x;
  if (std::abs(denom) < 1e-10) {
    return 0.0;
  }
  return (1 + x - 8 * x * x) / denom;
}

double cosThetaStar(const TLorentzVector& tau, const TLorentzVector& vis) {
  const TVector3 boost = tau.BoostVector();
  TLorentzVector visRest(vis);
  visRest.Boost(-boost);
  const TVector3 vVis = visRest.Vect();
  const TVector3 vTau = tau.Vect();
  if (vVis.Mag() < 1e-12 || vTau.Mag() < 1e-12) {
    return 0.0;
  }
  return std::cos(vVis.Angle(vTau));
}

namespace {
double clampUnit(double c) { return std::max(-1.0, std::min(1.0, c)); }

// Common angular formula of wVariab / wVariabRECO, written in the same order as the original.
double omegaFormula(double cosTheta, double sinTheta, double cosPsi, double cosBeta, double mRho) {
  const double r = kMTau * kMTau / mRho / mRho;
  const double anglePsi = std::acos(cosPsi);
  const double wA = (-2 + kMTau * kMTau / mRho / mRho + 2 * (1 + kMTau * kMTau / mRho / mRho) * (3 * cosPsi * cosPsi - 1) /
                                                           2 * (3 * cosBeta * cosBeta - 1) / 2) *
                    cosTheta;
  const double wB = 3 * std::sqrt(r) * (3 * cosBeta * cosBeta - 1) / 2 * std::sin(2 * anglePsi) * sinTheta;
  const double wC = 2 + r - 2 * (1 - r) * (3 * cosPsi * cosPsi - 1) / 2 * (3 * cosBeta * cosBeta - 1) / 2;
  return (wA + wB) / wC;
}
} // namespace

RhoOmega rhoOmegaGen(const TLorentzVector& tau, const TLorentzVector& rho, const TLorentzVector& pion, double beamE) {
  TLorentzVector rhoTauRest(rho);
  rhoTauRest.Boost(-tau.BoostVector());
  TLorentzVector pionRhoRest(pion);
  pionRhoRest.Boost(-rho.BoostVector());

  const double thetaRho = rhoTauRest.Vect().Angle(tau.Vect());
  const double cosBeta = std::cos(pionRhoRest.Vect().Angle(rho.Vect()));
  const double x = rho.E() / tau.E();
  const double sqrts = beamE * 2;
  const double mRho = rho.M();
  const double cosPsi = clampUnit((x * (kMTau * kMTau + mRho * mRho) - 2 * mRho * mRho) /
                                  ((kMTau * kMTau - mRho * mRho) * std::sqrt(x * x - 4 * mRho * mRho / sqrts / sqrts)));
  RhoOmega out;
  out.cosTheta = std::cos(thetaRho);
  out.cosPsi = cosPsi;
  out.cosBeta = cosBeta;
  out.omega = omegaFormula(std::cos(thetaRho), std::sin(thetaRho), cosPsi, cosBeta, mRho);
  return out;
}

RhoOmega rhoOmegaReco(const TLorentzVector& rho, const TLorentzVector& pion, double beamE) {
  TLorentzVector pionRhoRest(pion);
  pionRhoRest.Boost(-rho.BoostVector());

  const double mRho = rho.M();
  const double sqrts = beamE * 2;
  const double x = rho.E() / beamE;
  const double cosTheta = clampUnit((2 * x * kMTau * kMTau - kMTau * kMTau - mRho * mRho) / (kMTau * kMTau - mRho * mRho) /
                                    std::sqrt(1 - 4 * kMTau * kMTau / sqrts / sqrts));
  const double angleTheta = std::acos(cosTheta);
  const double cosBeta = std::cos(pionRhoRest.Vect().Angle(rho.Vect()));
  const double cosPsi = clampUnit((x * (kMTau * kMTau + mRho * mRho) - 2 * mRho * mRho) /
                                  ((kMTau * kMTau - mRho * mRho) * std::sqrt(std::abs(x * x - 4 * mRho * mRho / sqrts / sqrts))));
  RhoOmega out;
  out.cosTheta = cosTheta;
  out.cosPsi = cosPsi;
  out.cosBeta = cosBeta;
  out.omega = omegaFormula(cosTheta, std::sin(angleTheta), cosPsi, cosBeta, mRho);
  return out;
}

double perTauWeight(const TLorentzVector& tau, double h, double newATau, int tauPdg, double sin2eff) {
  const double aE = asymmetryFromSin2(sin2eff);
  const double z = zTauMinus(tau, tauPdg);
  const double pSM = polarisation(z, aE, aE);
  const double pNew = polarisation(z, newATau, aE);
  const double denom = 1 + pSM * h;
  const double numer = 1 + pNew * h;
  return std::abs(denom) > 1e-12 ? numer / denom : 1.0;
}

double jointWeight(const TLorentzVector& tau, double h, double hOther, double newATau, int tauPdg, double sin2eff) {
  const double aE = asymmetryFromSin2(sin2eff);
  const double z = zTauMinus(tau, tauPdg);
  const double pSM = polarisation(z, aE, aE);
  const double pNew = polarisation(z, newATau, aE);
  const double sum = h + hOther;
  const double cross = h * hOther;
  const double denom = 1 + pSM * sum + cross;
  const double numer = 1 + pNew * sum + cross;
  return std::abs(denom) > 1e-12 ? numer / denom : 1.0;
}

} // namespace tautool::pol
