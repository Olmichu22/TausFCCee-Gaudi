#pragma once
// Reader of the MDecs trees of TausFCCee (outtree_original) into EventData. Used to validate
// the analysis on exactly the same reconstructed inputs as the original.
#include "k4TauAnalysis/pol/EventData.h"

#include <memory>
#include <string>

class TFile;
class TTree;

namespace tautool::pol {

class TreeSource {
public:
  explicit TreeSource(const std::string& path, const std::string& treeName = "outtree_original");
  ~TreeSource();
  long entries() const;
  /// Reads entry i into ev. Returns false past the end.
  bool read(long i, EventData& ev);
  /// Reads only the reco ids of the pair (cheap pre-filter on the channel).
  std::array<int, 2> pairRecoIds(long i);

private:
  struct Buffers;
  std::unique_ptr<TFile> m_file;
  TTree* m_tree = nullptr;
  std::unique_ptr<Buffers> m_b;
};

} // namespace tautool::pol
