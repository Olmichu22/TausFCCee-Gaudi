// polTemplates: selection (CutSet) + templates (F1-F4) on MDecs trees of the original, writing a
// BINED file in the format of makeCosBins_MDecs, the cutflow and, optionally, one row per
// event of the channels for event-by-event validation.
//
//   polTemplates --samples samples.yaml --cutset cutset.yaml -o BINED.root
//                [--events events.root] [--threads N] [--max-entries N]
//                [--podio | --podio-events PolEvents_<variation>]
//
// With --podio the sample paths are PolSelection outputs (PolEvents): the selection and the
// template quantities are read from them instead of being computed from the trees.
// --podio-events reads another PolEvent collection of the same files, e.g. the one of a
// systematic variation written by runPolFromReco.py (every sample must have it).
#include "k4TauAnalysis/pol/PodioSource.h"
#include "k4TauAnalysis/pol/Samples.h"
#include "k4TauAnalysis/pol/Selection.h"
#include "k4TauAnalysis/pol/Templates.h"
#include "k4TauAnalysis/pol/TreeSource.h"

#include "ROOT/TThreadExecutor.hxx"
#include "TFile.h"
#include "TROOT.h"
#include "TTree.h"

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

using namespace tautool::pol;

namespace {
struct EventRow {
  long entry;
  int channel;
  std::uint32_t levels;
  int pass;
  EventRecord rec;
};

struct SampleResult {
  std::unique_ptr<SampleHistograms> hists;
  Cutflow cutflow;
  std::vector<EventRow> rows;
};

SampleResult runSample(const SampleCfg& s, const CutSet& cs, const TemplateConfig& tc, int nThreads, long maxEntries,
                       bool keepRows, bool podio, const std::string& eventsColl) {
  long n = podio ? PodioSource(s.path).entries() : TreeSource(s.path).entries();
  if (maxEntries > 0) {
    n = std::min(n, maxEntries);
  }
  const int nChunks = std::max(1, nThreads * 4);
  std::vector<SampleResult> parts(nChunks);
  // Reco ids of the channels, to read only the entries of interest
  std::vector<std::array<int, 2>> ids;
  for (const auto& ch : cs.channels()) {
    ids.push_back({ch.roles[0].recoId, ch.roles[1].recoId});
  }
  auto work = [&](int k) {
    SampleResult& out = parts[k];
    out.hists = std::make_unique<SampleHistograms>(s.name + "_" + std::to_string(k), tc);
    const long lo = n * k / nChunks, hi = n * (k + 1) / nChunks;
    if (podio) {
      PodioSource src(s.path);
      for (long i = lo; i < hi; ++i) {
        SelectionResult sel;
        const EventRecord rec = src.readRecord(i, &sel.levels, &sel.pass, eventsColl);
        sel.channel = rec.channel;
        out.cutflow.fill(sel);
        if (sel.pass) {
          out.hists->fill(rec);
        }
        if (keepRows) {
          out.rows.push_back({rec.entry, sel.channel, sel.levels, sel.pass ? 1 : 0, rec});
        }
      }
      return;
    }
    TreeSource src(s.path);
    EventData ev;
    for (long i = lo; i < hi; ++i) {
      const auto pid = src.pairRecoIds(i);
      const bool inChannel = std::any_of(ids.begin(), ids.end(), [&](const auto& c) {
        return (pid[0] == c[0] && pid[1] == c[1]) || (pid[0] == c[1] && pid[1] == c[0]);
      });
      if (!inChannel) {
        continue; // L2 fails: no need to read the event
      }
      src.read(i, ev);
      const SelectionResult sel = cs.select(ev);
      out.cutflow.fill(sel);
      const EventRecord rec = makeRecord(ev, sel, cs, tc.sin2eff);
      if (sel.pass) {
        out.hists->fill(rec);
      }
      if (keepRows) {
        out.rows.push_back({i, sel.channel, sel.levels, sel.pass ? 1 : 0, rec});
      }
    }
  };
  ROOT::TThreadExecutor pool(nThreads);
  std::vector<int> chunks(nChunks);
  for (int k = 0; k < nChunks; ++k) {
    chunks[k] = k;
  }
  pool.Foreach(work, chunks);

  SampleResult total;
  total.hists = std::make_unique<SampleHistograms>(s.name, tc);
  for (auto& p : parts) {
    total.hists->add(*p.hists);
    total.cutflow.merge(p.cutflow);
    total.rows.insert(total.rows.end(), p.rows.begin(), p.rows.end());
  }
  return total;
}

void writeRows(TFile& f, const std::string& name, const std::vector<EventRow>& rows) {
  f.cd();
  TTree t(name.c_str(), "events of the channels");
  long entry;
  int channel, pass, tsig, osig;
  unsigned levels;
  double x, y, wP1, wM1;
  t.Branch("entry", &entry);
  t.Branch("channel", &channel);
  t.Branch("levels", &levels);
  t.Branch("pass", &pass);
  t.Branch("X", &x);
  t.Branch("Y", &y);
  t.Branch("w_aTauP1", &wP1);
  t.Branch("w_aTauM1", &wM1);
  t.Branch("target_signal", &tsig);
  t.Branch("other_signal", &osig);
  for (const auto& r : rows) {
    entry = r.entry;
    channel = r.channel;
    levels = r.levels;
    pass = r.pass;
    x = r.rec.x;
    y = r.rec.y;
    wP1 = r.rec.w.aTauP1;
    wM1 = r.rec.w.aTauM1;
    tsig = r.rec.targetSignal;
    osig = r.rec.otherSignal;
    t.Fill();
  }
  t.Write();
}
} // namespace

int main(int argc, char** argv) {
  std::string samplesPath, cutsetPath, outPath, eventsPath;
  int nThreads = std::max(1U, std::thread::hardware_concurrency() / 2);
  long maxEntries = -1;
  bool podio = false;
  std::string eventsColl = "PolEvents";
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() { return std::string(argv[++i]); };
    if (a == "--samples") {
      samplesPath = next();
    } else if (a == "--cutset") {
      cutsetPath = next();
    } else if (a == "-o") {
      outPath = next();
    } else if (a == "--events") {
      eventsPath = next();
    } else if (a == "--threads") {
      nThreads = std::stoi(next());
    } else if (a == "--max-entries") {
      maxEntries = std::stol(next());
    } else if (a == "--podio") {
      podio = true;
    } else if (a == "--podio-events") {
      podio = true;
      eventsColl = next();
    } else {
      std::cerr << "unknown option " << a << "\n";
      return 2;
    }
  }
  if (samplesPath.empty() || cutsetPath.empty() || outPath.empty()) {
    std::cerr << "usage: polTemplates --samples S.yaml --cutset C.yaml -o BINED.root [--events E.root] "
                 "[--threads N] [--max-entries N] [--podio | --podio-events PolEvents_<variation>]\n";
    return 2;
  }
  ROOT::EnableThreadSafety();
  const CutSet cs = CutSet::fromYaml(cutsetPath);
  std::cout << cs.describe();

  const SamplesConfig scfg = SamplesConfig::fromYaml(samplesPath);
  TemplateConfig tc;
  tc.sin2eff = scfg.sin2eff;
  tc.bgDef = scfg.bgDef;
  const double lumi = scfg.lumiPb;
  const std::vector<SampleCfg>& samples = scfg.samples;

  std::unique_ptr<TFile> evFile;
  if (!eventsPath.empty()) {
    evFile.reset(TFile::Open(eventsPath.c_str(), "RECREATE"));
  }
  std::vector<SampleResult> results;
  std::vector<ExternalBackground> external;
  for (const auto& s : samples) {
    std::cout << "== sample " << s.name << " (" << s.path << ")\n";
    results.push_back(runSample(s, cs, tc, nThreads, maxEntries, evFile != nullptr, podio, eventsColl));
    const SampleResult& r = results.back();
    std::cout << r.cutflow.table(cs);
    std::printf("selected (all) %.1f, signal %.1f, weight L.sigma/N = %.10g\n", r.hists->all.GetSumOfWeights(),
                r.hists->signal.GetSumOfWeights(), lumi * s.xsecPb / s.nGen);
    if (evFile) {
      writeRows(*evFile, "events_" + s.name, r.rows);
    }
  }
  for (std::size_t k = 1; k < samples.size(); ++k) {
    external.push_back({samples[k].tag, results[k].hists.get(), lumi * samples[k].xsecPb / samples[k].nGen});
  }
  writeBined(outPath, *results[0].hists, lumi * samples[0].xsecPb / samples[0].nGen, external, tc);
  std::cout << "[OK] " << outPath << "\n";
  return 0;
}
