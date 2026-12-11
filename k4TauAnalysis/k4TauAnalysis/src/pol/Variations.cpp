#include "k4TauAnalysis/pol/Variations.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tautool::pol::syst {

namespace {
  constexpr double kTwoPi = 2.0 * M_PI;

  Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
  }
  double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
  double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
  Vec3 scaled(const Vec3& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }

  // Rodrigues' rotation of v around axis (normalised here) by angle
  Vec3 rotate(const Vec3& v, const Vec3& axisIn, double angle) {
    const Vec3 axis = scaled(axisIn, 1.0 / norm(axisIn));
    const Vec3 c = cross(axis, v);
    const double ca = std::cos(angle), sa = std::sin(angle), d = dot(axis, v) * (1 - ca);
    return {v[0] * ca + c[0] * sa + axis[0] * d, v[1] * ca + c[1] * sa + axis[1] * d,
            v[2] * ca + c[2] * sa + axis[2] * d};
  }

  // Unit vector perpendicular to v, built with the axis of the smallest |component|
  Vec3 orthogonal(const Vec3& v) {
    Vec3 ref{0, 0, 0};
    if (std::abs(v[0]) <= std::abs(v[1]) && std::abs(v[0]) <= std::abs(v[2])) {
      ref[0] = 1;
    } else if (std::abs(v[1]) <= std::abs(v[2])) {
      ref[1] = 1;
    } else {
      ref[2] = 1;
    }
    const Vec3 o = cross(v, ref);
    return scaled(o, 1.0 / norm(o));
  }
} // namespace

Kind kindFromString(const std::string& s) {
  if (s == "PhEnUp")
    return Kind::PhotonEnergyUp;
  if (s == "PhEnDown")
    return Kind::PhotonEnergyDown;
  if (s == "PhDir")
    return Kind::PhotonDirection;
  if (s == "ChPUp")
    return Kind::ChargedUp;
  if (s == "ChPDown")
    return Kind::ChargedDown;
  throw std::invalid_argument("unknown variation kind '" + s + "' (PhEnUp, PhEnDown, PhDir, ChPUp, ChPDown)");
}

std::string kindName(Kind k) {
  switch (k) {
  case Kind::PhotonEnergyUp:
    return "PhEnUp";
  case Kind::PhotonEnergyDown:
    return "PhEnDown";
  case Kind::PhotonDirection:
    return "PhDir";
  case Kind::ChargedUp:
    return "ChPUp";
  case Kind::ChargedDown:
    return "ChPDown";
  }
  return "?";
}

bool applies(Kind k, int pdg, double charge, const Vec3& p) {
  if (k == Kind::ChargedUp || k == Kind::ChargedDown) {
    return charge != 0;
  }
  return std::abs(pdg) == 22 && norm(p) > 0.0;
}

Vec3 photonEnergyShift(const Vec3& p, double m, double factor, double constant, bool up) {
  const double pmag = norm(p);
  const double e = std::sqrt(pmag * pmag + m * m);
  const double stoch = factor / std::sqrt(std::max(e, 1e-12));
  const double sigma = std::sqrt(stoch * stoch + constant * constant) * e;
  const double eNew = up ? e + sigma : std::max(e - sigma, 1e-8);
  // TVector3::Theta / Phi of the original
  const double perp = std::sqrt(p[0] * p[0] + p[1] * p[1]);
  const double theta = std::atan2(perp, p[2]);
  const double phi = (p[0] == 0 && p[1] == 0) ? 0.0 : std::atan2(p[1], p[0]);
  return {eNew * std::sin(theta) * std::cos(phi), eNew * std::sin(theta) * std::sin(phi), eNew * std::cos(theta)};
}

Vec3 rotateDirection(const Vec3& p, double theta, double phi) {
  const double pmag = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  const Vec3 v0{p[0] / (pmag + 1e-8), p[1] / (pmag + 1e-8), p[2] / (pmag + 1e-8)};
  const Vec3 perpAxis = rotate(orthogonal(v0), v0, phi);
  const Vec3 dir = rotate(v0, perpAxis, theta);
  return scaled(dir, pmag);
}

Vec3 chargedScale(const Vec3& p, double constant, bool up) {
  const double s = 1.0 + (up ? constant : -constant);
  return scaled(p, s);
}

DirectionRng::DirectionRng(std::uint64_t seed, std::uint64_t run, std::uint64_t event) : m_uniform(0.0, kTwoPi) {
  std::seed_seq seq{static_cast<std::uint32_t>(seed),  static_cast<std::uint32_t>(seed >> 32),
                    static_cast<std::uint32_t>(run),   static_cast<std::uint32_t>(run >> 32),
                    static_cast<std::uint32_t>(event), static_cast<std::uint32_t>(event >> 32)};
  m_gen.seed(seq);
}

std::array<double, 2> DirectionRng::next() {
  const double z = m_normal(m_gen);
  const double phi = m_uniform(m_gen);
  return {z, phi};
}

Vec3 vary(const Variation& v, int pdg, double charge, const Vec3& p, double m, DirectionRng* rng) {
  if (!applies(v.kind, pdg, charge, p)) {
    return p;
  }
  switch (v.kind) {
  case Kind::PhotonEnergyUp:
  case Kind::PhotonEnergyDown:
    return photonEnergyShift(p, m, v.factor, v.constant, v.kind == Kind::PhotonEnergyUp);
  case Kind::PhotonDirection: {
    if (!rng) {
      throw std::logic_error("photon direction smearing without random generator");
    }
    const auto r = rng->next();
    return rotateDirection(p, v.sigmaTheta * r[0], r[1]);
  }
  case Kind::ChargedUp:
  case Kind::ChargedDown:
    return chargedScale(p, v.constant, v.kind == Kind::ChargedUp);
  }
  return p;
}

} // namespace tautool::pol::syst
