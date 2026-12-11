#pragma once
// Reader of podio files of the polarisation analysis outside Gaudi: the input collections
// (as EventData) and the PolSelection output (as EventRecord), plus the sample metadata.
#include "k4TauAnalysis/pol/EventData.h"
#include "k4TauAnalysis/pol/Templates.h"

#include <memory>
#include <string>

namespace podio {
class ROOTReader;
}

namespace tautool::pol {

class PodioSource {
public:
  explicit PodioSource(const std::string& path);
  ~PodioSource();
  long entries() const;
  /// Input collections of entry i -> EventData.
  void read(long i, EventData& ev);
  /// PolEvents of entry i -> EventRecord; returns the cutflow bits and pass flag too.
  /// events: name of the PolEvent collection (one per systematic variation).
  EventRecord readRecord(long i, std::uint32_t* levels = nullptr, bool* pass = nullptr,
                         const std::string& events = "PolEvents");

  // Sample metadata written by the importer / PolSelection (empty or 0 when absent)
  std::string sampleName() const { return m_name; }
  double xsecPb() const { return m_xsec; }
  double nGen() const { return m_nGen; }

private:
  std::unique_ptr<podio::ROOTReader> m_reader;
  std::string m_name;
  double m_xsec = 0, m_nGen = 0;
};

} // namespace tautool::pol
