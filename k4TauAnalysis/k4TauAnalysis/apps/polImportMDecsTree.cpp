// polImportMDecsTree: converts an MDecs tree of TausFCCee into a podio file with the input
// collections of PolSelection (see PodioConvert.h), so the analysis runs on exactly the reco
// inputs of the original. Only events whose reco pair falls in a channel of the CutSet are
// written: this is L2 applied first, and the order of the levels does not change what passes.
// The sample metadata (name, cross section, N_gen) goes to the metadata frame.
//
//   polImportMDecsTree --tree T.root -o out.root --cutset C.yaml
//                      (--samples S.yaml --sample NAME | --name N --xsec-pb X --ngen N)
//                      [--max-entries N] [--all-events]
#include "k4TauAnalysis/pol/PodioConvert.h"
#include "k4TauAnalysis/pol/Samples.h"
#include "k4TauAnalysis/pol/TreeSource.h"

#include "podio/Frame.h"
#include "podio/ROOTWriter.h"

#include <algorithm>
#include <iostream>
#include <string>

using namespace tautool::pol;

int main(int argc, char** argv) {
  std::string treePath, outPath, cutsetPath, samplesPath, sampleName, name;
  double xsec = 0, ngen = 0;
  long maxEntries = -1;
  bool allEvents = false;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "--tree") {
      treePath = next();
    } else if (a == "-o") {
      outPath = next();
    } else if (a == "--cutset") {
      cutsetPath = next();
    } else if (a == "--samples") {
      samplesPath = next();
    } else if (a == "--sample") {
      sampleName = next();
    } else if (a == "--name") {
      name = next();
    } else if (a == "--xsec-pb") {
      xsec = std::stod(next());
    } else if (a == "--ngen") {
      ngen = std::stod(next());
    } else if (a == "--max-entries") {
      maxEntries = std::stol(next());
    } else if (a == "--all-events") {
      allEvents = true;
    } else {
      std::cerr << "unknown option " << a << "\n";
      return 2;
    }
  }
  if (!samplesPath.empty()) {
    const SamplesConfig sc = SamplesConfig::fromYaml(samplesPath);
    const auto it = std::find_if(sc.samples.begin(), sc.samples.end(), [&](const SampleCfg& s) { return s.name == sampleName; });
    if (it == sc.samples.end()) {
      std::cerr << "sample " << sampleName << " not in " << samplesPath << "\n";
      return 2;
    }
    name = it->name;
    xsec = it->xsecPb;
    ngen = it->nGen;
    if (treePath.empty()) {
      treePath = it->path;
    }
  }
  if (treePath.empty() || outPath.empty() || (cutsetPath.empty() && !allEvents) || name.empty()) {
    std::cerr << "usage: polImportMDecsTree --tree T.root -o out.root (--cutset C.yaml | --all-events)\n"
                 "         (--samples S.yaml --sample NAME | --name N --xsec-pb X --ngen N) [--max-entries N]\n";
    return 2;
  }

  std::vector<std::array<int, 2>> ids;
  if (!allEvents) {
    for (const auto& ch : CutSet::fromYaml(cutsetPath).channels()) {
      ids.push_back({ch.roles[0].recoId, ch.roles[1].recoId});
    }
  }

  TreeSource src(treePath);
  long n = src.entries();
  if (maxEntries > 0) {
    n = std::min(n, maxEntries);
  }
  podio::ROOTWriter writer(outPath);
  EventData ev;
  long written = 0;
  for (long i = 0; i < n; ++i) {
    if (!allEvents) {
      const auto pid = src.pairRecoIds(i);
      const bool inChannel = std::any_of(ids.begin(), ids.end(), [&](const auto& c) {
        return (pid[0] == c[0] && pid[1] == c[1]) || (pid[0] == c[1] && pid[1] == c[0]);
      });
      if (!inChannel) {
        continue;
      }
    }
    src.read(i, ev);
    auto cols = podioio::toPodio(ev);
    podio::Frame frame;
    frame.put(std::move(cols.header), podioio::names::kHeader);
    frame.put(std::move(cols.candidates), podioio::names::kCandidates);
    frame.put(std::move(cols.pairTaus), podioio::names::kPairTaus);
    frame.put(std::move(cols.pairReco), podioio::names::kPairReco);
    frame.put(std::move(cols.pairPions), podioio::names::kPairPions);
    frame.put(std::move(cols.pairGen), podioio::names::kPairGen);
    frame.put(std::move(cols.counts), podioio::names::kCounts);
    writer.writeFrame(frame, podio::Category::Event);
    ++written;
  }
  podio::Frame meta;
  meta.putParameter("pol.sample", name);
  meta.putParameter("pol.xsecPb", xsec);
  meta.putParameter("pol.nGen", ngen);
  meta.putParameter("pol.sourceTree", treePath);
  meta.putParameter("pol.sourceEntries", static_cast<int>(n));
  meta.putParameter("pol.cutset", allEvents ? std::string("all events") : cutsetPath);
  writer.writeFrame(meta, podio::Category::Metadata);
  writer.finish();
  std::cout << "[OK] " << outPath << ": " << written << " of " << n << " entries\n";
  return 0;
}
