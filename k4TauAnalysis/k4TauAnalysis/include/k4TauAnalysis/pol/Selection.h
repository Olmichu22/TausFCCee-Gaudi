#pragma once
// Declarative selection of the polarisation analysis (design doc §1).
//
// Levels, evaluated in this order:
//   L0 candidate : every reco candidate on its own        -> pool
//   L1 event     : the pool and event-wide quantities
//   L2 channel   : reco ids of the pair -> channel and roles
//   L3 role      : each tau according to its role in the channel
//   L4 pair      : variables of the selected taus together
//
// Every cut is a RangeCut<Context>: a named variable from the registry of its context and a
// range. Adding a cut on an existing variable is one line of YAML; a new variable is one
// registerVariable<Context>(name, function) call.
#include "k4TauAnalysis/pol/EventData.h"

#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace YAML {
class Node;
}

namespace tautool::pol {

// ── Contexts: what a variable of each level sees ─────────────────────────────
struct CandidateCtx {
  const EventData& ev;
  const Candidate& cand;
};
struct EventCtx {
  const EventData& ev;
  const std::vector<int>& pool;  // indices of the candidates passing L0
};
struct TauCtx {
  const EventData& ev;
  const TauData& tau;
};
struct PairCtx {
  const EventData& ev;
  const TauData& first;   // taus ordered by role
  const TauData& second;
};

// ── Variable registry ────────────────────────────────────────────────────────
template <class Ctx> using VarFn = std::function<double(const Ctx&)>;

template <class Ctx> std::map<std::string, VarFn<Ctx>>& variableTable();

/// Registers a variable for the context Ctx. Overwrites an existing name.
template <class Ctx> void registerVariable(const std::string& name, VarFn<Ctx> fn) {
  variableTable<Ctx>()[name] = std::move(fn);
}
/// Variable of context Ctx by name; throws std::invalid_argument if unknown.
template <class Ctx> const VarFn<Ctx>& variable(const std::string& name);

/// Registers the built-in variables (idempotent). Called by CutSet.
void registerBuiltinVariables();

// ── Cuts ─────────────────────────────────────────────────────────────────────
/// One free edge of a cut, i.e. one parameter of the optimiser.
struct FreeEdge {
  double lo = 0;  // bounds of the parameter
  double hi = 0;
};

template <class Ctx> struct RangeCut {
  std::string var;
  VarFn<Ctx> fn;
  double lo = -std::numeric_limits<double>::infinity();
  double hi = std::numeric_limits<double>::infinity();
  bool loStrict = false;  // v > lo instead of v >= lo
  bool hiStrict = false;  // v < hi instead of v <= hi
  std::optional<FreeEdge> freeLo;
  std::optional<FreeEdge> freeHi;
  double freeGap = 0;  // both edges free: the optimiser keeps lo < hi - freeGap (optimize.gap)

  double value(const Ctx& c) const { return fn(c); }
  bool passValue(double v) const {
    const bool okLo = loStrict ? v > lo : v >= lo;
    const bool okHi = hiStrict ? v < hi : v <= hi;
    return okLo && okHi;  // NaN fails, as the original's eval of a comparison
  }
  bool pass(const Ctx& c) const { return passValue(fn(c)); }
  std::string describe() const;
};

struct Role {
  std::string name;
  int recoId = -999;  // reco id that defines the role
  int genId = -999;   // gen decay id of a correctly reconstructed tau in this role
  std::vector<RangeCut<TauCtx>> cuts;
};

struct Channel {
  std::string name;
  std::vector<Role> roles;  // exactly two for now (pair analysis)
  std::vector<RangeCut<PairCtx>> pairCuts;
};

/// Bits of SelectionResult::levels.
enum Level : std::uint32_t { kL0 = 1U << 0, kL1 = 1U << 1, kL2 = 1U << 2, kL3 = 1U << 3, kL4 = 1U << 4 };

struct SelectionResult {
  int channel = -1;                  // index in CutSet::channels(), -1 if no channel
  std::array<int, 2> tauOfRole{-1, -1};  // index in EventData::taus of each role
  std::uint32_t levels = 0;          // bit per level passed
  bool pass = false;
};

class CutSet {
public:
  static CutSet fromYaml(const std::string& path);
  static CutSet fromNode(const YAML::Node& node);

  const std::string& name() const { return m_name; }
  const std::vector<Channel>& channels() const { return m_channels; }

  /// Full selection of one event.
  SelectionResult select(const EventData& ev) const;

  /// Pool of an event (indices of the candidates passing L0).
  std::vector<int> pool(const EventData& ev) const;

  // ── Parameters for the optimiser (design doc §2) ──
  struct Parameter {
    std::string label;  // e.g. "rho_e/rho/P:min"
    double lo, hi;      // bounds
    double value;       // current value
  };
  std::vector<Parameter> parameters() const;
  void setParameters(const std::vector<double>& x);

  /// x[iMin] < x[iMax] - gap, for every cut with both edges free (indices in parameters()).
  struct Constraint {
    std::size_t iMin, iMax;
    double gap;
  };
  std::vector<Constraint> constraints() const;

  /// YAML of the cuts at their current values (no optimize blocks): the frozen WP.
  std::string toYaml() const;

  /// Copy with every free edge at its most open bound (design doc §1.3).
  CutSet loosened() const;

  /// Human-readable dump of all cuts.
  std::string describe() const;

  // Direct access for the per-event precomputation of the optimiser.
  const std::vector<RangeCut<CandidateCtx>>& candidateCuts() const { return m_candidate; }
  const std::vector<RangeCut<EventCtx>>& eventCuts() const { return m_event; }
  std::vector<RangeCut<EventCtx>>& eventCuts() { return m_event; }
  std::vector<Channel>& channels() { return m_channels; }

private:
  template <class F> void forEachFreeEdge(F&& f);
  std::string m_name;
  std::vector<RangeCut<CandidateCtx>> m_candidate;
  std::vector<RangeCut<EventCtx>> m_event;
  std::vector<Channel> m_channels;
};

/// Weighted cutflow per level and channel.
class Cutflow {
public:
  void fill(const SelectionResult& r, double w = 1.0);
  void merge(const Cutflow& o);
  std::string table(const CutSet& cs) const;
  double count(int channel, Level level) const;

private:
  double m_total = 0, m_l0 = 0, m_l1 = 0;
  std::map<int, std::array<double, 3>> m_byChannel;  // L2, L3, L4 per channel
};

} // namespace tautool::pol
