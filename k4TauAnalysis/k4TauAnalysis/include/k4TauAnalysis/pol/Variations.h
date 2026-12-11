#pragma once
// Object-level variations of the reconstructed particles for the systematics of the
// polarisation analysis. Port of the --photon-syst variations of the original
// (TauAnalysis/TTreesTausLong.vary_photons + modules/tauReco.*_error_p4_extremes):
//
//   photon energy    every photon (|PDG| = 22, |p| > 0) moved coherently to E(1 +- s),
//                    s = factor/sqrt(E) (+) const, keeping its direction (PhEnUp / PhEnDown)
//   photon direction every photon rotated by theta ~ N(0, sigmaTheta) around a random axis
//                    perpendicular to it, keeping |p| and E (PhDir, a smearing)
//   charged momentum every particle with charge != 0 moved to |p|(1 +- const), keeping its
//                    direction and mass (ChPUp / ChPDown)
//
// Only the arithmetic lives here (no edm4hep), so it can be checked against the original
// function by function. The Gaudi algorithm PFOVariation applies it to a PFO collection.
#include <array>
#include <cstdint>
#include <random>
#include <string>

namespace tautool::pol::syst {

enum class Kind { PhotonEnergyUp, PhotonEnergyDown, PhotonDirection, ChargedUp, ChargedDown };

Kind kindFromString(const std::string& s); // "PhEnUp", "PhEnDown", "PhDir", "ChPUp", "ChPDown"
std::string kindName(Kind k);

struct Variation {
  Kind kind = Kind::PhotonEnergyUp;
  double factor = 0;     // photon energy: stochastic term [GeV^1/2]
  double constant = 0;   // photon energy: constant term; charged: relative momentum shift
  double sigmaTheta = 0; // photon direction [rad]
};

using Vec3 = std::array<double, 3>;

/// Whether the variation acts on a particle (photons with |p| > 0, or charged particles).
bool applies(Kind k, int pdg, double charge, const Vec3& p);

/// Photon energy shift: E = sqrt(p^2 + m^2), E' = E +- sigma_E (E' >= 1e-8), p' = E' along the
/// direction of p (as electromagnetic_energy_error_p4_extremes).
Vec3 photonEnergyShift(const Vec3& p, double m, double factor, double constant, bool up);

/// Rotation of the direction of p by the angle theta around the axis perpendicular to p at
/// azimuth phi, keeping |p| (as electromagnetic_direction_error_p4_extremes, including its
/// 1e-8 regulator in the normalisation).
Vec3 rotateDirection(const Vec3& p, double theta, double phi);

/// Momentum scale: p' = p (1 +- constant).
Vec3 chargedScale(const Vec3& p, double constant, bool up);

/// Random numbers of the direction smearing. One generator per (seed, run, event), so the
/// result does not depend on the threads or on the order of the events, and every
/// sigmaTheta with the same seed sees the same draws (theta = sigmaTheta * N(0,1)).
class DirectionRng {
public:
  DirectionRng(std::uint64_t seed, std::uint64_t run, std::uint64_t event);
  /// (N(0,1), U(0, 2 pi)) for the next photon.
  std::array<double, 2> next();

private:
  std::mt19937_64 m_gen;
  std::normal_distribution<double> m_normal{0.0, 1.0};
  std::uniform_real_distribution<double> m_uniform;
};

/// Varied momentum of one particle (unchanged if the variation does not apply). rng is only
/// used, once per photon it applies to, by the direction smearing.
Vec3 vary(const Variation& v, int pdg, double charge, const Vec3& p, double m, DirectionRng* rng);

} // namespace tautool::pol::syst
