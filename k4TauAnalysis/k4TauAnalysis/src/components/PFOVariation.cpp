// PFOVariation: varied copy of a PFO collection for the object-level systematics of the
// polarisation analysis (port of --photon-syst of the original, see pol/Variations.h).
// Every PFO is cloned (relations to tracks, clusters and particles kept) and the ones the
// variation acts on get the varied momentum; the mass is kept and the energy is set to
// sqrt(p'^2 + m^2). The downstream chain (RecoTauBuilder, PolEventCounter, ...) runs on the
// output collection unchanged.
//
// Kind: PhEnUp / PhEnDown (Factor, Constant), PhDir (SigmaTheta, Seed), ChPUp / ChPDown
// (Constant). The direction smearing is seeded by (Seed, runNumber, eventNumber).
#include "Gaudi/Property.h"
#include "k4FWCore/Transformer.h"

#include "edm4hep/EventHeaderCollection.h"
#include "edm4hep/ReconstructedParticleCollection.h"

#include "k4TauAnalysis/pol/Variations.h"

#include <cmath>
#include <optional>
#include <string>

using namespace tautool::pol;

struct PFOVariation final
    : k4FWCore::Transformer<edm4hep::ReconstructedParticleCollection(const edm4hep::EventHeaderCollection&,
                                                                     const edm4hep::ReconstructedParticleCollection&)> {

  PFOVariation(const std::string& name, ISvcLocator* svcLoc)
      : Transformer(name, svcLoc, {KeyValues("EventHeader", {"EventHeader"}), KeyValues("InputPFOs", {"PandoraPFOs"})},
                    {KeyValues("OutputPFOs", {"PandoraPFOs_varied"})}) {}

  Gaudi::Property<std::string> m_kind{this, "Kind", "", "PhEnUp, PhEnDown, PhDir, ChPUp or ChPDown"};
  Gaudi::Property<double> m_factor{this, "Factor", 0.0, "Photon energy: stochastic term [GeV^1/2]"};
  Gaudi::Property<double> m_constant{this, "Constant", 0.0,
                                     "Photon energy: constant term; charged: relative momentum shift"};
  Gaudi::Property<double> m_sigmaTheta{this, "SigmaTheta", 0.0, "Photon direction smearing [rad]"};
  Gaudi::Property<unsigned long> m_seed{this, "Seed", 12345, "Seed of the direction smearing"};

  StatusCode initialize() override {
    if (auto sc = Transformer::initialize(); sc.isFailure()) {
      return sc;
    }
    try {
      m_var.kind = syst::kindFromString(m_kind.value());
    } catch (const std::exception& e) {
      error() << e.what() << endmsg;
      return StatusCode::FAILURE;
    }
    m_var.factor = m_factor;
    m_var.constant = m_constant;
    m_var.sigmaTheta = m_sigmaTheta;
    if (!(m_var.factor >= 0 && m_var.constant >= 0 && m_var.sigmaTheta >= 0)) {
      error() << "Factor, Constant and SigmaTheta must be >= 0" << endmsg;
      return StatusCode::FAILURE;
    }
    info() << "Variation " << syst::kindName(m_var.kind) << ": factor " << m_var.factor << ", constant "
           << m_var.constant << ", sigmaTheta " << m_var.sigmaTheta << ", seed " << m_seed.value() << endmsg;
    return StatusCode::SUCCESS;
  }

  edm4hep::ReconstructedParticleCollection
  operator()(const edm4hep::EventHeaderCollection& header,
             const edm4hep::ReconstructedParticleCollection& pfos) const override {
    std::optional<syst::DirectionRng> rng;
    if (m_var.kind == syst::Kind::PhotonDirection) {
      if (header.empty()) {
        throw std::runtime_error("PFOVariation: the direction smearing needs the EventHeader");
      }
      rng.emplace(m_seed.value(), header[0].getRunNumber(), header[0].getEventNumber());
    }
    edm4hep::ReconstructedParticleCollection out;
    for (const auto& pfo : pfos) {
      auto c = pfo.clone();
      const auto& mom = pfo.getMomentum();
      const syst::Vec3 p{mom.x, mom.y, mom.z};
      const double m = pfo.getMass();
      if (syst::applies(m_var.kind, pfo.getPDG(), pfo.getCharge(), p)) {
        const syst::Vec3 q = syst::vary(m_var, pfo.getPDG(), pfo.getCharge(), p, m, rng ? &*rng : nullptr);
        c.setMomentum(edm4hep::Vector3f{static_cast<float>(q[0]), static_cast<float>(q[1]), static_cast<float>(q[2])});
        c.setEnergy(static_cast<float>(std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + m * m)));
      }
      out.push_back(c);
    }
    return out;
  }

private:
  syst::Variation m_var;
};

DECLARE_COMPONENT(PFOVariation)
