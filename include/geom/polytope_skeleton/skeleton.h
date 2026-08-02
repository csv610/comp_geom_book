#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/polytope/polytope.h>

#include <algorithm>

#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] std::vector<std::vector<size_t>> polytope_graph(
    const Polytope<T>& p) {
  auto verts = p.vertices();
  size_t n = verts.size();
  std::vector<std::vector<size_t>> adj(n);

  auto lattice = p.face_lattice();
  std::vector<std::pair<size_t, size_t>> edge_set;

  for (const auto& face : lattice) {
    if (face.size() < 2) continue;
    for (size_t i = 0; i < face.size(); ++i) {
      size_t a = face[i];
      size_t b = face[(i + 1) % face.size()];
      if (a > b) std::swap(a, b);
      edge_set.push_back({a, b});
    }
  }

  std::ranges::sort(edge_set);
  auto [fe, le] = std::ranges::unique(edge_set);
  edge_set.erase(fe, le);

  for (const auto& [a, b] : edge_set) {
    adj[a].push_back(b);
    adj[b].push_back(a);
  }

  return adj;
}

[[nodiscard]] inline size_t graph_diameter(
    const std::vector<std::vector<size_t>>& adj) {
  size_t n = adj.size();
  if (n <= 1) return 0;

  auto bfs = [&](size_t start) -> std::pair<size_t, size_t> {
    std::vector<size_t> dist(n, std::numeric_limits<size_t>::max());
    std::queue<size_t> q;
    dist[start] = 0;
    q.push(start);

    size_t farthest = start;
    while (!q.empty()) {
      size_t u = q.front();
      q.pop();
      for (size_t v : adj[u]) {
        if (dist[v] > dist[u] + 1) {
          dist[v] = dist[u] + 1;
          q.push(v);
          if (dist[v] > dist[farthest])
            farthest = v;
        }
      }
    }
    return {farthest, dist[farthest]};
  };

  auto [far, d1] = bfs(0);
  auto [far2, d] = bfs(far);
  return d;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> tutte_embedding(
    const std::vector<Point<T, 2>>& boundary,
    const std::vector<std::vector<size_t>>& adj,
    const std::vector<bool>& is_boundary) {
  size_t n = adj.size();
  if (n == 0) return {};

  std::vector<Point<T, 2>> coords(n);
  std::vector<bool> fixed(n, false);

  size_t boundary_idx = 0;
  for (size_t i = 0; i < n; ++i) {
    if (is_boundary[i] && boundary_idx < boundary.size()) {
      coords[i] = boundary[boundary_idx++];
      fixed[i] = true;
    }
  }

  std::vector<size_t> interior;
  for (size_t i = 0; i < n; ++i)
    if (!fixed[i]) interior.push_back(i);

  if (interior.empty()) return coords;

  for (size_t iter = 0; iter < 1000; ++iter) {
    T max_delta = T{0};
    for (size_t vi : interior) {
      if (adj[vi].empty()) continue;
      Point<T, 2> avg{T{0}};
      for (size_t nb : adj[vi])
        avg = avg + coords[nb];
      avg = avg / static_cast<T>(adj[vi].size());

      T delta = coords[vi].squared_distance(avg);
      if (delta > max_delta) max_delta = delta;
      coords[vi] = avg;
    }
    if (max_delta < epsilon<T>) break;
  }

  return coords;
}

[[nodiscard]] inline bool is_planar_graph(
    const std::vector<std::vector<size_t>>& adj) {
  size_t n = adj.size();
  size_t m = 0;
  for (const auto& neighbors : adj) m += neighbors.size();
  m /= 2;

  if (n <= 4) return true;

  if (m > 3 * n - 6) return false;

  auto has_k5 = [&]() -> bool {
    if (n < 5) return false;
    std::vector<size_t> verts(n);
    std::iota(verts.begin(), verts.end(), size_t{0});

    for (size_t a = 0; a < n; ++a)
      for (size_t b = a + 1; b < n; ++b)
        for (size_t c = b + 1; c < n; ++c)
          for (size_t d = c + 1; d < n; ++d)
            for (size_t e = d + 1; e < n; ++e) {
              auto connected = [&](size_t x, size_t y) {
                return std::ranges::find(adj[x], y) != adj[x].end();
              };
              bool complete = true;
              std::array vs{a, b, c, d, e};
              for (size_t i = 0; i < 5 && complete; ++i)
                for (size_t j = i + 1; j < 5 && complete; ++j)
                  if (!connected(vs[i], vs[j])) complete = false;
              if (complete) return true;
            }
    return false;
  };

  auto has_k33 = [&]() -> bool {
    if (n < 6) return false;
    for (size_t a = 0; a < n; ++a)
      for (size_t b = a + 1; b < n; ++b)
        for (size_t c = b + 1; c < n; ++c)
          for (size_t x = 0; x < n; ++x) {
            if (x == a || x == b || x == c) continue;
            for (size_t y = x + 1; y < n; ++y) {
              if (y == a || y == b || y == c) continue;
              for (size_t z = y + 1; z < n; ++z) {
                if (z == a || z == b || z == c) continue;
                auto connected = [&](size_t x, size_t y) {
                  return std::ranges::find(adj[x], y) != adj[x].end();
                };
                bool complete = true;
                std::array left{a, b, c};
                std::array right{x, y, z};
                for (size_t i = 0; i < 3 && complete; ++i)
                  for (size_t j = 0; j < 3 && complete; ++j)
                    if (!connected(left[i], right[j])) complete = false;
                if (complete) return true;
              }
            }
          }
    return false;
  };

  return !has_k5() && !has_k33();
}

} // namespace geom
