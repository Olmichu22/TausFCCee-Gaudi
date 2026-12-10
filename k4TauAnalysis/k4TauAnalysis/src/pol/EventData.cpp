#include "k4TauAnalysis/pol/EventData.h"
#include "k4TauAnalysis/pol/Physics.h"

namespace tautool::pol {

TLorentzVector Kinematics::p4() const { return makeP4(p, theta, phi, e); }

} // namespace tautool::pol
