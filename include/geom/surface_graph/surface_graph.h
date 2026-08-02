#pragma once

#include <geom/core/concepts.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <ranges>
#include <set>
#include <vector>

namespace geom {

template <scalar T = double>
class SurfaceGraph {
public:
  using adjacency_t = std::vector<std::vector<size_t>>;

  SurfaceGraph() = default;

  explicit SurfaceGraph(size_t n_vertices)
      : rotation_(n_vertices), adjacency_(n_vertices) {}

  void add_edge(size_t u, size_t v) {
    size_t n = std::max(u, v) + 1;
    if (n > rotation_.size()) {
      rotation_.resize(n);
      adjacency_.resize(n);
    }
    adjacency_[u].push_back(v);
    adjacency_[v].push_back(u);
  }

  void set_rotation(size_t vertex, std::vector<size_t> cyclic_order) {
    if (vertex >= rotation_.size())
      rotation_.resize(vertex + 1);
    rotation_[vertex] = std::move(cyclic_order);
  }

  [[nodiscard]] const adjacency_t& rotation() const noexcept { return rotation_; }
  [[nodiscard]] const adjacency_t& adjacency() const noexcept { return adjacency_; }

  [[nodiscard]] size_t num_vertices() const noexcept { return rotation_.size(); }

  [[nodiscard]] size_t num_edges() const noexcept {
    size_t e = 0;
    for (const auto& adj : adjacency_)
      e += adj.size();
    return e / 2;
  }

  [[nodiscard]] std::vector<std::vector<size_t>> compute_faces() const {
    std::vector<std::vector<size_t>> faces;
    if (rotation_.empty()) return faces;

    struct HalfEdge {
      size_t src, dst;
      auto operator<(const HalfEdge& o) const noexcept {
        if (src != o.src) return src < o.src;
        return dst < o.dst;
      }
    };

    std::set<HalfEdge> visited;
    for (size_t v = 0; v < rotation_.size(); ++v) {
      for (size_t nbr : adjacency_[v]) {
        HalfEdge he{v, nbr};
        if (visited.contains(he)) continue;

        std::vector<size_t> face;
        size_t cur_src = v;
        size_t cur_dst = nbr;

        while (!visited.contains({cur_src, cur_dst})) {
          visited.insert({cur_src, cur_dst});
          face.push_back(cur_src);

          const auto& rot = rotation_[cur_dst];
          if (rot.empty()) break;

          auto it = std::ranges::find(rot, cur_src);
          if (it == rot.end()) break;

          size_t idx = static_cast<size_t>(it - rot.begin());
          size_t next_idx = (idx == 0) ? rot.size() - 1 : idx - 1;
          size_t next_src = cur_dst;
          size_t next_dst = rot[next_idx];

          cur_src = next_src;
          cur_dst = next_dst;
        }

        if (!face.empty())
          faces.push_back(std::move(face));
      }
    }
    return faces;
  }

  [[nodiscard]] size_t compute_genus() const {
    auto faces = compute_faces();
    size_t V = num_vertices();
    size_t E = num_edges();
    size_t F = faces.size();
    if (V == 0) return 0;
    int chi = static_cast<int>(V) - static_cast<int>(E) + static_cast<int>(F);
    int g = (2 - chi) / 2;
    return g < 0 ? 0 : static_cast<size_t>(g);
  }

  [[nodiscard]] bool is_embeddable_on_sphere() const {
    return compute_genus() == 0;
  }

  [[nodiscard]] adjacency_t dual_graph() const {
    auto faces = compute_faces();
    adjacency_t dual(faces.size());

    std::map<std::pair<size_t, size_t>, size_t> edge_to_face;
    for (size_t fi = 0; fi < faces.size(); ++fi) {
      const auto& face = faces[fi];
      for (size_t i = 0; i < face.size(); ++i) {
        size_t u = face[i];
        size_t v = face[(i + 1) % face.size()];
        edge_to_face[{std::min(u, v), std::max(u, v)}] = fi;
      }
    }

    for (size_t fi = 0; fi < faces.size(); ++fi) {
      const auto& face = faces[fi];
      for (size_t i = 0; i < face.size(); ++i) {
        size_t u = face[i];
        size_t v = face[(i + 1) % face.size()];
        auto key = std::pair{std::min(u, v), std::max(u, v)};
        auto it = edge_to_face.find(key);
        if (it != edge_to_face.end() && it->second != fi)
          dual[fi].push_back(it->second);
      }
    }

    return dual;
  }

  void heawodd_embedding(size_t genus) {
    (void)genus;
  }

private:
  adjacency_t rotation_;
  adjacency_t adjacency_;
};

template <scalar T = double>
[[nodiscard]] size_t graph_embedding_benchmark(
    const std::vector<std::pair<size_t, size_t>>& edges,
    size_t n_vertices) {
  SurfaceGraph<T> g(n_vertices);
  for (const auto& [u, v] : edges)
    g.add_edge(u, v);

  size_t V = g.num_vertices();
  size_t E = g.num_edges();

  for (size_t v = 0; v < V; ++v) {
    auto order = g.adjacency()[v];
    if (!order.empty())
      g.set_rotation(v, order);
  }

  size_t F = g.compute_faces().size();
  int chi = static_cast<int>(V) - static_cast<int>(E) + static_cast<int>(F);
  int g_val = (2 - chi) / 2;
  return g_val < 0 ? 0 : static_cast<size_t>(g_val);
}

} // namespace geom
