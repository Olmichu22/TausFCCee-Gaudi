#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/Physics.h"
#include "k4TauAnalysis/pol/Templates.h"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace tautool::pol {

// ── Registry ─────────────────────────────────────────────────────────────────
template <class Ctx> std::map<std::string, VarFn<Ctx>>& variableTable() {
  static std::map<std::string, VarFn<Ctx>> table;
  return table;
}

template <class Ctx> const VarFn<Ctx>& variable(const std::string& name) {
  const auto& t = variableTable<Ctx>();
  const auto it = t.find(name);
  if (it == t.end()) {
    std::string known;
    for (const auto& [k, _] : t) {
      known += " " + k;
    }
    throw std::invalid_argument("unknown variable '" + name + "' for this level; known:" + known);
  }
  return it->second;
}

template std::map<std::string, VarFn<CandidateCtx>>& variableTable<CandidateCtx>();
template std::map<std::string, VarFn<EventCtx>>& variableTable<EventCtx>();
template std::map<std::string, VarFn<TauCtx>>& variableTable<TauCtx>();
template std::map<std::string, VarFn<PairCtx>>& variableTable<PairCtx>();
template const VarFn<CandidateCtx>& variable<CandidateCtx>(const std::string&);
template const VarFn<EventCtx>& variable<EventCtx>(const std::string&);
template const VarFn<TauCtx>& variable<TauCtx>(const std::string&);
template const VarFn<PairCtx>& variable<PairCtx>(const std::string&);

namespace {
// Acceptance of the candidates entering the event-level quantities (rhoTreeUtils.event_cut_vars).
constexpr double kEvtCosAcc = 0.95;
bool isInvalidId(int id) { return id == -1 || id == -20 || id == -21; }

// myutils.dRAngle: distance in the (theta, phi) plane, on the 4-vectors built with make_p4
double dRAngle(const TLorentzVector& a, const TLorentzVector& b) {
  double dphi = a.Phi() - b.Phi();
  if (dphi > M_PI) {
    dphi = 2 * M_PI - dphi;
  }
  if (dphi < -M_PI) {
    dphi = 2 * M_PI + dphi;
  }
  const double dtheta = a.Theta() - b.Theta();
  return std::sqrt(dtheta * dtheta + dphi * dphi);
}
} // namespace

void registerBuiltinVariables() {
  static bool done = false;
  if (done) {
    return;
  }
  done = true;
  // L0: candidates
  registerVariable<CandidateCtx>("P", [](const CandidateCtx& c) { return c.cand.p; });
  registerVariable<CandidateCtx>("theta", [](const CandidateCtx& c) { return c.cand.theta; });
  registerVariable<CandidateCtx>("abs_cos_theta", [](const CandidateCtx& c) { return std::abs(std::cos(c.cand.theta)); });

  // L1: event
  registerVariable<EventCtx>("n_pool", [](const EventCtx& c) { return static_cast<double>(c.pool.size()); });
  registerVariable<EventCtx>("pool_all_valid", [](const EventCtx& c) {
    return std::none_of(c.pool.begin(), c.pool.end(), [&](int k) { return isInvalidId(c.ev.candidates[k].id); }) ? 1.0 : 0.0;
  });
  // Highest P of an electron candidate that is not one of the pair (P > 0, |cos| < 0.95); -1 if none.
  registerVariable<EventCtx>("max_p_extra_electron", [](const EventCtx& c) {
    double best = -1.0;
    bool found = false;
    for (const auto& cand : c.ev.candidates) {
      if (!(cand.p > 0 && std::abs(std::cos(cand.theta)) < kEvtCosAcc) || cand.id != -11) {
        continue;
      }
      const bool inPair = std::any_of(c.ev.taus.begin(), c.ev.taus.end(),
                                      [&](const TauData& t) { return !(std::abs(cand.p - t.recoVis.p) > 1e-9); });
      if (!inPair && (!found || cand.p > best)) {
        best = cand.p;
        found = true;
      }
    }
    return best;
  });
  registerVariable<EventCtx>("n_charged", [](const EventCtx& c) { return static_cast<double>(c.ev.nCharged); });
  registerVariable<EventCtx>("n_photons", [](const EventCtx& c) { return static_cast<double>(c.ev.nPhotons); });
  registerVariable<EventCtx>("z_reco_mass", [](const EventCtx& c) { return c.ev.zRecoMass; });

  // L3: tau in its role (raw reco values, as the original cuts)
  registerVariable<TauCtx>("P", [](const TauCtx& c) { return c.tau.recoVis.p; });
  registerVariable<TauCtx>("E", [](const TauCtx& c) { return c.tau.recoVis.e; });
  registerVariable<TauCtx>("vis_mass", [](const TauCtx& c) { return c.tau.recoVis.m; });
  registerVariable<TauCtx>("theta", [](const TauCtx& c) { return c.tau.recoVis.theta; });
  registerVariable<TauCtx>("abs_cos_theta", [](const TauCtx& c) { return std::abs(std::cos(c.tau.recoVis.theta)); });
  registerVariable<TauCtx>("charge", [](const TauCtx& c) { return c.tau.recoCharge; });
  // recoCharge * (theta - 1.570796): the charge-signed polar angle cut of the rho-e WP, with the
  // same truncated constant as the original expression
  registerVariable<TauCtx>("charge_theta_offset",
                           [](const TauCtx& c) { return c.tau.recoCharge * (c.tau.recoVis.theta - 1.570796); });
  registerVariable<TauCtx>("energy_fraction",
                           [](const TauCtx& c) { return c.ev.beamE > 0 ? c.tau.recoVis.e / c.ev.beamE : 0.0; });

  // L4: pair
  registerVariable<PairCtx>("dR", [](const PairCtx& c) { return dRAngle(c.first.recoVis.p4(), c.second.recoVis.p4()); });
  registerVariable<PairCtx>("z_reco_mass", [](const PairCtx& c) { return c.ev.zRecoMass; });
  // Signed cos(theta) of the template Y axis (cutopt cosRhoFwd_max cuts on it)
  registerVariable<TauCtx>("signed_cos_theta", [](const TauCtx& c) { return signedCosTheta(c.tau); });
  registerVariable<PairCtx>("e_sum_fraction", [](const PairCtx& c) {
    return c.ev.beamE > 0 ? (c.first.recoVis.e + c.second.recoVis.e) / (2.0 * c.ev.beamE) : 0.0;
  });
}

// ── RangeCut ─────────────────────────────────────────────────────────────────
template <class Ctx> std::string RangeCut<Ctx>::describe() const {
  std::ostringstream os;
  os.precision(10);
  const bool hasLo = std::isfinite(lo), hasHi = std::isfinite(hi);
  if (hasLo && hasHi && lo == hi && !loStrict && !hiStrict) {
    os << var << " == " << lo;
  } else {
    if (hasLo) {
      os << lo << (loStrict ? " < " : " <= ");
    }
    os << var;
    if (hasHi) {
      os << (hiStrict ? " < " : " <= ") << hi;
    }
  }
  if (freeLo) {
    os << "  [free min in " << freeLo->lo << ", " << freeLo->hi << "]";
  }
  if (freeHi) {
    os << "  [free max in " << freeHi->lo << ", " << freeHi->hi << "]";
  }
  return os.str();
}

namespace {
template <class Ctx> RangeCut<Ctx> parseCut(const YAML::Node& n) {
  RangeCut<Ctx> c;
  c.var = n["var"].as<std::string>();
  c.fn = variable<Ctx>(c.var);
  if (n["eq"]) {
    c.lo = c.hi = n["eq"].as<double>();
  }
  if (n["min"]) {
    c.lo = n["min"].as<double>();
  }
  if (n["gt"]) {
    c.lo = n["gt"].as<double>();
    c.loStrict = true;
  }
  if (n["max"]) {
    c.hi = n["max"].as<double>();
  }
  if (n["lt"]) {
    c.hi = n["lt"].as<double>();
    c.hiStrict = true;
  }
  if (const auto opt = n["optimize"]) {
    auto edge = [&](const char* key, std::optional<FreeEdge>& e, double current) {
      if (!opt[key]) {
        return;
      }
      const auto b = opt[key].as<std::vector<double>>();
      if (b.size() != 2 || !(b[0] < b[1])) {
        throw std::invalid_argument("optimize." + std::string(key) + " of '" + c.var + "' needs [low, high]");
      }
      if (!std::isfinite(current)) {
        throw std::invalid_argument("optimize." + std::string(key) + " of '" + c.var + "' needs an initial value");
      }
      e = FreeEdge{b[0], b[1]};
    };
    edge("min", c.freeLo, c.lo);
    edge("max", c.freeHi, c.hi);
    if (opt["gap"]) {
      if (!c.freeLo || !c.freeHi) {
        throw std::invalid_argument("optimize.gap of '" + c.var + "' needs both edges free");
      }
      c.freeGap = opt["gap"].as<double>();
    }
  }
  return c;
}

template <class Ctx> std::vector<RangeCut<Ctx>> parseCuts(const YAML::Node& n) {
  std::vector<RangeCut<Ctx>> out;
  if (n) {
    for (const auto& c : n) {
      out.push_back(parseCut<Ctx>(c));
    }
  }
  return out;
}
} // namespace

// ── CutSet ───────────────────────────────────────────────────────────────────
CutSet CutSet::fromYaml(const std::string& path) {
  const YAML::Node root = YAML::LoadFile(path);
  return fromNode(root["cutset"] ? root["cutset"] : root);
}

CutSet CutSet::fromNode(const YAML::Node& n) {
  registerBuiltinVariables();
  CutSet cs;
  cs.m_name = n["name"] ? n["name"].as<std::string>() : "cutset";
  cs.m_candidate = parseCuts<CandidateCtx>(n["candidate"]);
  cs.m_event = parseCuts<EventCtx>(n["event"]);
  for (const auto& cn : n["channels"]) {
    Channel ch;
    ch.name = cn["name"].as<std::string>();
    for (const auto& rn : cn["roles"]) {
      Role r;
      r.name = rn["name"].as<std::string>();
      r.recoId = rn["reco_id"].as<int>();
      r.genId = rn["gen_id"].as<int>();
      r.cuts = parseCuts<TauCtx>(rn["cuts"]);
      ch.roles.push_back(std::move(r));
    }
    if (ch.roles.size() != 2) {
      throw std::invalid_argument("channel " + ch.name + ": exactly two roles are supported");
    }
    ch.pairCuts = parseCuts<PairCtx>(cn["pair"]);
    cs.m_channels.push_back(std::move(ch));
  }
  return cs;
}

std::vector<int> CutSet::pool(const EventData& ev) const {
  std::vector<int> out;
  for (int k = 0; k < static_cast<int>(ev.candidates.size()); ++k) {
    const CandidateCtx c{ev, ev.candidates[k]};
    if (std::all_of(m_candidate.begin(), m_candidate.end(), [&](const auto& cut) { return cut.pass(c); })) {
      out.push_back(k);
    }
  }
  return out;
}

SelectionResult CutSet::select(const EventData& ev) const {
  // Every level is evaluated (no short-circuit), so the result also says which levels failed.
  SelectionResult r;
  const std::vector<int> pl = pool(ev);
  r.levels |= kL0;
  const EventCtx ec{ev, pl};
  if (std::all_of(m_event.begin(), m_event.end(), [&](const auto& cut) { return cut.pass(ec); })) {
    r.levels |= kL1;
  }
  for (int ci = 0; ci < static_cast<int>(m_channels.size()); ++ci) {
    const auto& roles = m_channels[ci].roles;
    if (ev.taus[0].recoId == roles[0].recoId && ev.taus[1].recoId == roles[1].recoId) {
      r.tauOfRole = {0, 1};
    } else if (ev.taus[1].recoId == roles[0].recoId && ev.taus[0].recoId == roles[1].recoId) {
      r.tauOfRole = {1, 0};
    } else {
      continue;
    }
    r.channel = ci;
    break;
  }
  if (r.channel < 0) {
    return r;
  }
  r.levels |= kL2;
  const Channel& ch = m_channels[r.channel];
  bool rolesOk = true;
  for (int k = 0; k < 2 && rolesOk; ++k) {
    const TauCtx tc{ev, ev.taus[r.tauOfRole[k]]};
    rolesOk = std::all_of(ch.roles[k].cuts.begin(), ch.roles[k].cuts.end(), [&](const auto& cut) { return cut.pass(tc); });
  }
  if (rolesOk) {
    r.levels |= kL3;
  }
  const PairCtx pc{ev, ev.taus[r.tauOfRole[0]], ev.taus[r.tauOfRole[1]]};
  if (std::all_of(ch.pairCuts.begin(), ch.pairCuts.end(), [&](const auto& cut) { return cut.pass(pc); })) {
    r.levels |= kL4;
  }
  r.pass = (r.levels & (kL1 | kL2 | kL3 | kL4)) == (kL1 | kL2 | kL3 | kL4);
  return r;
}

template <class F> void CutSet::forEachFreeEdge(F&& f) {
  auto visit = [&](const std::string& scope, auto& cuts) {
    for (auto& c : cuts) {
      if (c.freeLo) {
        f(scope + "/" + c.var + ":min", *c.freeLo, c.lo);
      }
      if (c.freeHi) {
        f(scope + "/" + c.var + ":max", *c.freeHi, c.hi);
      }
    }
  };
  visit("candidate", m_candidate);
  visit("event", m_event);
  for (auto& ch : m_channels) {
    for (auto& r : ch.roles) {
      visit(ch.name + "/" + r.name, r.cuts);
    }
    visit(ch.name + "/pair", ch.pairCuts);
  }
}

std::vector<CutSet::Parameter> CutSet::parameters() const {
  std::vector<Parameter> out;
  const_cast<CutSet*>(this)->forEachFreeEdge(
      [&](const std::string& label, const FreeEdge& e, double& v) { out.push_back({label, e.lo, e.hi, v}); });
  return out;
}

void CutSet::setParameters(const std::vector<double>& x) {
  std::size_t k = 0;
  forEachFreeEdge([&](const std::string&, const FreeEdge&, double& v) {
    if (k >= x.size()) {
      throw std::invalid_argument("setParameters: too few values");
    }
    v = x[k++];
  });
  if (k != x.size()) {
    throw std::invalid_argument("setParameters: too many values");
  }
}

std::vector<CutSet::Constraint> CutSet::constraints() const {
  std::vector<Constraint> out;
  std::size_t k = 0;
  auto visit = [&](const auto& cuts) {
    for (const auto& c : cuts) {
      const std::size_t iLo = k;
      k += (c.freeLo ? 1 : 0) + (c.freeHi ? 1 : 0);
      if (c.freeLo && c.freeHi) {
        out.push_back({iLo, iLo + 1, c.freeGap});
      }
    }
  };
  // same order as forEachFreeEdge
  visit(m_candidate);
  visit(m_event);
  for (const auto& ch : m_channels) {
    for (const auto& r : ch.roles) {
      visit(r.cuts);
    }
    visit(ch.pairCuts);
  }
  return out;
}

namespace {
template <class Ctx> void cutsToYaml(std::ostringstream& os, const std::vector<RangeCut<Ctx>>& cuts, const std::string& ind) {
  for (const auto& c : cuts) {
    os << ind << "- {var: " << c.var;
    if (std::isfinite(c.lo) && c.lo == c.hi && !c.loStrict && !c.hiStrict) {
      os << ", eq: " << c.lo;
    } else {
      if (std::isfinite(c.lo)) {
        os << (c.loStrict ? ", gt: " : ", min: ") << c.lo;
      }
      if (std::isfinite(c.hi)) {
        os << (c.hiStrict ? ", lt: " : ", max: ") << c.hi;
      }
    }
    os << "}\n";
  }
}
} // namespace

std::string CutSet::toYaml() const {
  std::ostringstream os;
  os.precision(10);
  os << "cutset:\n  name: " << m_name << "\n";
  os << "  candidate:" << (m_candidate.empty() ? " []" : "") << "\n";
  cutsToYaml(os, m_candidate, "    ");
  os << "  event:" << (m_event.empty() ? " []" : "") << "\n";
  cutsToYaml(os, m_event, "    ");
  os << "  channels:\n";
  for (const auto& ch : m_channels) {
    os << "    - name: " << ch.name << "\n      roles:\n";
    for (const auto& r : ch.roles) {
      os << "        - name: " << r.name << "\n          reco_id: " << r.recoId << "\n          gen_id: " << r.genId
         << "\n          cuts:" << (r.cuts.empty() ? " []" : "") << "\n";
      cutsToYaml(os, r.cuts, "            ");
    }
    os << "      pair:" << (ch.pairCuts.empty() ? " []" : "") << "\n";
    cutsToYaml(os, ch.pairCuts, "        ");
  }
  return os.str();
}

CutSet CutSet::loosened() const {
  CutSet out = *this;
  out.m_name = m_name + "_loose";
  // A free lower edge goes to its lowest bound, a free upper edge to its highest one.
  out.forEachFreeEdge([](const std::string& label, const FreeEdge& e, double& v) {
    v = label.ends_with(":min") ? e.lo : e.hi;
  });
  return out;
}

std::string CutSet::describe() const {
  std::ostringstream os;
  os << "CutSet " << m_name << "\n  L0 candidate:\n";
  for (const auto& c : m_candidate) {
    os << "    " << c.describe() << "\n";
  }
  os << "  L1 event:\n";
  for (const auto& c : m_event) {
    os << "    " << c.describe() << "\n";
  }
  for (const auto& ch : m_channels) {
    os << "  channel " << ch.name << "\n";
    for (const auto& r : ch.roles) {
      os << "    role " << r.name << " (reco id " << r.recoId << ", gen id " << r.genId << ")\n";
      for (const auto& c : r.cuts) {
        os << "      " << c.describe() << "\n";
      }
    }
    os << "    pair:\n";
    for (const auto& c : ch.pairCuts) {
      os << "      " << c.describe() << "\n";
    }
  }
  return os.str();
}

template struct RangeCut<CandidateCtx>;
template struct RangeCut<EventCtx>;
template struct RangeCut<TauCtx>;
template struct RangeCut<PairCtx>;

// ── Cutflow ──────────────────────────────────────────────────────────────────
void Cutflow::fill(const SelectionResult& r, double w) {
  m_total += w;
  if (r.levels & kL0) {
    m_l0 += w;
  }
  if (r.levels & kL1) {
    m_l1 += w;
  }
  // Cumulative: each level counts the events that also passed all the previous ones
  if (r.channel >= 0 && (r.levels & kL1)) {
    auto& c = m_byChannel[r.channel];
    const bool l3 = r.levels & kL3;
    c[0] += w;
    c[1] += l3 ? w : 0;
    c[2] += (l3 && (r.levels & kL4)) ? w : 0;
  }
}

void Cutflow::merge(const Cutflow& o) {
  m_total += o.m_total;
  m_l0 += o.m_l0;
  m_l1 += o.m_l1;
  for (const auto& [ci, c] : o.m_byChannel) {
    for (int k = 0; k < 3; ++k) {
      m_byChannel[ci][k] += c[k];
    }
  }
}

double Cutflow::count(int channel, Level level) const {
  if (level == kL0) {
    return m_l0;
  }
  if (level == kL1) {
    return m_l1;
  }
  const auto it = m_byChannel.find(channel);
  if (it == m_byChannel.end()) {
    return 0;
  }
  return level == kL2 ? it->second[0] : level == kL3 ? it->second[1] : it->second[2];
}

std::string Cutflow::table(const CutSet& cs) const {
  std::ostringstream os;
  os.precision(10);
  os << "events read            " << m_total << "\nL1 event               " << m_l1 << "\n";
  for (const auto& [ci, c] : m_byChannel) {
    const std::string n = cs.channels()[ci].name;
    os << "L2 channel " << n << "  " << c[0] << "\nL3 roles   " << n << "  " << c[1] << "\nL4 pair    " << n << "  " << c[2]
       << "\n";
  }
  return os.str();
}

} // namespace tautool::pol
