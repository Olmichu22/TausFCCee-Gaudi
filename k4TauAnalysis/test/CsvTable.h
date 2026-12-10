#pragma once
// Minimal reader of the CSV reference tables written by validation/reference/*.py.
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace tautool::test {

class CsvTable {
public:
  explicit CsvTable(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
      return;
    }
    std::string line;
    std::getline(in, line);
    int k = 0;
    for (const auto& name : split(line)) {
      m_col[name] = k++;
    }
    while (std::getline(in, line)) {
      std::vector<double> row;
      for (const auto& field : split(line)) {
        row.push_back(field == "nan" ? NAN : std::strtod(field.c_str(), nullptr));
      }
      m_rows.push_back(std::move(row));
    }
  }
  bool ok() const { return !m_rows.empty(); }
  std::size_t size() const { return m_rows.size(); }
  double get(std::size_t row, const std::string& col) const { return m_rows.at(row).at(m_col.at(col)); }

private:
  static std::vector<std::string> split(std::string line) {
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ',')) {
      out.push_back(field);
    }
    return out;
  }
  std::map<std::string, int> m_col;
  std::vector<std::vector<double>> m_rows;
};

/// Tracks the largest relative difference of a named quantity, with an absolute floor.
struct Comparator {
  explicit Comparator(double tolerance, double absFloor = 1e-12) : tol(tolerance), floor(absFloor) {}
  double tol;
  double floor;
  int failures = 0;
  std::map<std::string, double> maxDiff;
  std::map<std::string, long> count;

  void check(const std::string& name, double got, double ref) {
    if (std::isnan(ref) && std::isnan(got)) {
      return;
    }
    const double diff = std::abs(got - ref) / std::max(std::abs(ref), floor / tol);
    maxDiff[name] = std::max(maxDiff[name], std::isnan(diff) ? INFINITY : diff);
    count[name]++;
    if (!(diff <= tol)) {
      failures++;
    }
  }
};

} // namespace tautool::test
