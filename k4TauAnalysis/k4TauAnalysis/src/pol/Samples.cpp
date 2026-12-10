#include "k4TauAnalysis/pol/Samples.h"

#include <yaml-cpp/yaml.h>

namespace tautool::pol {

SamplesConfig SamplesConfig::fromYaml(const std::string& path) {
  const YAML::Node y = YAML::LoadFile(path);
  SamplesConfig c;
  c.lumiPb = y["lumi_pb"].as<double>();
  c.sin2eff = y["sin2eff"].as<double>(c.sin2eff);
  c.bgDef = bgDefFromString(y["bg_def"].as<std::string>("rho_only"));
  auto read = [](const YAML::Node& n, bool sig) {
    SampleCfg s;
    s.name = n["name"].as<std::string>();
    s.tag = n["tag"].as<std::string>(s.name);
    s.path = n["path"].as<std::string>();
    s.xsecPb = n["xsec_pb"].as<double>();
    s.nGen = n["ngen"].as<double>();
    s.isSignal = sig;
    return s;
  };
  c.samples.push_back(read(y["signal"], true));
  for (const auto& n : y["external"]) {
    c.samples.push_back(read(n, false));
  }
  return c;
}

} // namespace tautool::pol
