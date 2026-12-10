#pragma once
// Sample configuration (config/polarization/samples/*.yaml): the signal sample and the
// external backgrounds, with their weights L * sigma / N_gen.
#include "k4TauAnalysis/pol/Templates.h"

#include <string>
#include <vector>

namespace tautool::pol {

struct SampleCfg {
  std::string name, tag, path;
  double xsecPb = 0, nGen = 0;
  bool isSignal = false;
};

struct SamplesConfig {
  double lumiPb = 0;
  double sin2eff = 0.2315;
  BgDef bgDef = BgDef::TargetOnly;
  std::vector<SampleCfg> samples;  // [0] is the signal sample, then the externals

  double weight(std::size_t k) const { return lumiPb * samples[k].xsecPb / samples[k].nGen; }
  static SamplesConfig fromYaml(const std::string& path);
};

} // namespace tautool::pol
