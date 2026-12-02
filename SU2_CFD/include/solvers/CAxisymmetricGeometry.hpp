#pragma once

#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

class CAxisymmetricGeometry {
public:

  using Vec2 = std::array<double, 2>;
  using EdgeKey = std::pair<unsigned long, unsigned long>;
  using BoundaryKey = std::pair<std::string, unsigned long>;

  struct NodeData {
    double z;
    double r;
    double area2D;
    double volume;
  };

private:

  std::map<unsigned long, NodeData> nodes_;
  std::map<EdgeKey, Vec2> edges_;
  std::map<BoundaryKey, Vec2> boundaries_;

  static std::vector<std::string> Split(
      const std::string& line) {

    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;

    while (std::getline(ss, field, ',')) {
      fields.push_back(field);
    }

    return fields;
  }

  static unsigned long ParseID(
      const std::string& value) {

    const double x = std::stod(value);

    if (!std::isfinite(x) || x < 0.0 ||
        std::floor(x) != x || x > 1.0e12) {
      throw std::runtime_error("Invalid point ID");
    }

    return static_cast<unsigned long>(x);
  }

  static double ParseValue(
      const std::string& value) {

    const double x = std::stod(value);

    if (!std::isfinite(x)) {
      throw std::runtime_error("Non-finite geometry value");
    }

    return x;
  }

public:

  void Load(const std::string& directory) {

    nodes_.clear();
    edges_.clear();
    boundaries_.clear();

    std::string line;

    // =========================================
    // 1. Physical control volumes
    // =========================================

    {
      std::ifstream file(
          directory + "/rev26c_geometry.csv");

      if (!file)
        throw std::runtime_error("Cannot open node CSV");

      std::getline(file, line);

      while (std::getline(file, line)) {

        if (line.empty()) continue;

        const auto f = Split(line);

        if (f.size() != 8)
          throw std::runtime_error("Invalid node CSV row");

        const auto id = ParseID(f[0]);

        NodeData data{
          ParseValue(f[1]),
          ParseValue(f[2]),
          ParseValue(f[3]),
          ParseValue(f[4])
        };

        if (data.volume <= 0.0 ||
            data.area2D <= 0.0 ||
            data.r < 0.0)
          throw std::runtime_error("Invalid control volume");

        if (!nodes_.emplace(id, data).second)
          throw std::runtime_error("Duplicate node ID");
      }
    }

    // =========================================
    // 2. Internal physical face normals
    // =========================================

    {
      std::ifstream file(
          directory + "/rev26d_internal_faces.csv");

      if (!file)
        throw std::runtime_error("Cannot open edge CSV");

      std::getline(file, line);

      while (std::getline(file, line)) {

        if (line.empty()) continue;

        const auto f = Split(line);

        if (f.size() != 8)
          throw std::runtime_error("Invalid edge CSV row");

        auto i = ParseID(f[0]);
        auto j = ParseID(f[1]);

        Vec2 normal{
          ParseValue(f[4]),
          ParseValue(f[5])
        };

        if (i == j || !nodes_.count(i) || !nodes_.count(j))
          throw std::runtime_error("Invalid edge connectivity");

        if (i > j) {
          std::swap(i, j);
          normal[0] *= -1.0;
          normal[1] *= -1.0;
        }

        if (!edges_.emplace(
              EdgeKey{i,j}, normal).second)
          throw std::runtime_error("Duplicate internal edge");
      }
    }

    // =========================================
    // 3. Physical boundary face normals
    // =========================================

    {
      std::ifstream file(
          directory + "/rev26d_boundary_faces.csv");

      if (!file)
        throw std::runtime_error("Cannot open boundary CSV");

      std::getline(file, line);

      while (std::getline(file, line)) {

        if (line.empty()) continue;

        const auto f = Split(line);

        if (f.size() != 4)
          throw std::runtime_error("Invalid boundary CSV row");

        const auto id = ParseID(f[1]);

        if (!nodes_.count(id))
          throw std::runtime_error("Unknown boundary node");

        auto& normal = boundaries_[{f[0], id}];

        normal[0] += ParseValue(f[2]);
        normal[1] += ParseValue(f[3]);
      }
    }

    if (nodes_.empty() || edges_.empty() ||
        boundaries_.empty())
      throw std::runtime_error("Empty geometry");
  }

  const NodeData& GetNode(unsigned long id) const {
    return nodes_.at(id);
  }

  double GetVolume(unsigned long id) const {
    return nodes_.at(id).volume;
  }

  double GetArea2D(unsigned long id) const {
    return nodes_.at(id).area2D;
  }

  Vec2 GetInternalNormal(
      unsigned long i, unsigned long j) const {

    if (i < j)
      return edges_.at({i,j});

    auto normal = edges_.at({j,i});

    return {-normal[0], -normal[1]};
  }

  Vec2 GetBoundaryNormal(
      const std::string& marker,
      unsigned long id) const {

    return boundaries_.at({marker,id});
  }

  std::size_t GetNumberOfNodes() const {
    return nodes_.size();
  }

  std::size_t GetNumberOfEdges() const {
    return edges_.size();
  }

  std::size_t GetNumberOfBoundaryNodes() const {
    return boundaries_.size();
  }

  double GetTotalVolume() const {

    double volume = 0.0;

    for (const auto& entry : nodes_)
      volume += entry.second.volume;

    return volume;
  }

  std::array<double, 2> CheckClosure() const {

    constexpr double pi =
        3.14159265358979323846;

    std::map<unsigned long, Vec2> sums;

    for (const auto& entry : nodes_)
      sums[entry.first] = {0.0, 0.0};

    for (const auto& entry : edges_) {

      const auto i = entry.first.first;
      const auto j = entry.first.second;
      const auto& a = entry.second;

      sums[i][0] += a[0];
      sums[i][1] += a[1];

      sums[j][0] -= a[0];
      sums[j][1] -= a[1];
    }

    for (const auto& entry : boundaries_) {

      const auto id = entry.first.second;

      sums[id][0] += entry.second[0];
      sums[id][1] += entry.second[1];
    }

    double errorZ = 0.0;
    double errorR = 0.0;

    for (const auto& entry : nodes_) {

      const auto id = entry.first;
      const double expectedR =
          2.0*pi*entry.second.area2D;

      const double ez = std::abs(sums[id][0]);
      const double er =
          std::abs(sums[id][1] - expectedR);

      if (ez > errorZ) errorZ = ez;
      if (er > errorR) errorR = er;
    }

    return {errorZ, errorR};
  }
};
