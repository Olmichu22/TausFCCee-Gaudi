#include "k4TauAnalysis/pol/PodioSource.h"
#include "k4TauAnalysis/pol/PodioConvert.h"

#include "podio/Frame.h"
#include "podio/ROOTReader.h"

namespace tautool::pol {

PodioSource::PodioSource(const std::string& path) : m_reader(std::make_unique<podio::ROOTReader>()) {
  m_reader->openFile(path);
  if (m_reader->getEntries(podio::Category::Metadata) > 0) {
    const podio::Frame meta(m_reader->readEntry(podio::Category::Metadata, 0));
    m_name = meta.getParameter<std::string>("pol.sample").value_or("");
    m_xsec = meta.getParameter<double>("pol.xsecPb").value_or(0.0);
    m_nGen = meta.getParameter<double>("pol.nGen").value_or(0.0);
  }
}

PodioSource::~PodioSource() = default;

long PodioSource::entries() const { return static_cast<long>(m_reader->getEntries(podio::Category::Event)); }

void PodioSource::read(long i, EventData& ev) {
  namespace n = podioio::names;
  const podio::Frame f(m_reader->readEntry(podio::Category::Event, i));
  podioio::fromPodio(
      &f.get<edm4hep::EventHeaderCollection>(n::kHeader), f.get<tautool::RecoTauCandidateCollection>(n::kCandidates),
      f.get<tautool::PolTauCollection>(n::kPairTaus), f.get<tautool::PolEventCollection>(n::kCounts), ev);
}

EventRecord PodioSource::readRecord(long i, std::uint32_t* levels, bool* pass, const std::string& events) {
  namespace n = podioio::names;
  const podio::Frame f(m_reader->readEntry(podio::Category::Event, i));
  const auto& hdr = f.get<edm4hep::EventHeaderCollection>(n::kHeader);
  const auto& evs = f.get<tautool::PolEventCollection>(events);
  const long entry = hdr.empty() ? i : static_cast<long>(hdr[0].getEventNumber());
  if (evs.size() != 1) {
    throw std::runtime_error(events + ": expected 1 element, got " + std::to_string(evs.size()) +
                             " (is the collection in the file?)");
  }
  if (levels) {
    *levels = evs[0].getCutflow();
  }
  if (pass) {
    *pass = evs[0].getPassed();
  }
  return podioio::recordFromPodio(evs[0], entry);
}

} // namespace tautool::pol
