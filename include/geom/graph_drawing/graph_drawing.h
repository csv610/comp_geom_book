#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <random>
#include <ranges>
#include <set>
#include <span>
#include <stack>
#include <vector>

namespace geom {
namespace graph_drawing {

namespace detail {

template <scalar T>
struct FRPoint {
  Point<T, 2> pos;
  Vector<T, 2> disp;
};

} // namespace detail

template <scalar T>
  requires floating_point<T>
std::vector<Point<T, 2>> force_directed_layout(
    size_t n_vertices,
    const std::vector<std::pair<size_t, size_t>>& edges,
    size_t iters,
    T spring_const,
    T repulsion_const) {
  if (n_vertices == 0) return {};
  std::mt19937 rng{std::random_device{}()};
  std::uniform_real_distribution<T> pos_dist(T{-10}, T{10});
  std::vector<detail::FRPoint<T>> vtx(n_vertices);
  for (auto& v : vtx)
    v.pos = Point<T, 2>{pos_dist(rng), pos_dist(rng)};
  std::vector<std::vector<size_t>> adj(n_vertices);
  for (const auto& [u, v] : edges) {
    if (u < n_vertices && v < n_vertices) {
      adj[u].push_back(v);
      adj[v].push_back(u);
    }
  }
  T k = spring_const;
  T rep = repulsion_const;
  T area = T{400};
  T temperature = T{10};
  for (size_t iter = 0; iter < iters; ++iter) {
    for (auto& v : vtx)
      v.disp = Vector<T, 2>{};
    for (size_t i = 0; i < n_vertices; ++i) {
      for (size_t j = i + 1; j < n_vertices; ++j) {
        Vector<T, 2> d(vtx[i].pos, vtx[j].pos);
        T dist = d.norm();
        if (approx_zero(dist)) {
          dist = epsilon<T>;
          d = Vector<T, 2>{epsilon<T>, epsilon<T>};
        }
        Vector<T, 2> f = d / dist * (rep * rep / dist);
        vtx[i].disp = vtx[i].disp + f;
        vtx[j].disp = vtx[j].disp - f;
      }
    }
    for (size_t i = 0; i < n_vertices; ++i) {
      for (size_t j : adj[i]) {
        if (j <= i) continue;
        Vector<T, 2> d(vtx[i].pos, vtx[j].pos);
        T dist = d.norm();
        if (approx_zero(dist)) {
          dist = epsilon<T>;
          d = Vector<T, 2>{epsilon<T>, epsilon<T>};
        }
        Vector<T, 2> f = d / dist * (dist * dist / k);
        vtx[i].disp = vtx[i].disp - f;
        vtx[j].disp = vtx[j].disp + f;
      }
    }
    for (auto& v : vtx) {
      T d = v.disp.norm();
      if (d > temperature) {
        v.disp = v.disp / d * temperature;
        v.pos = v.pos + v.disp.to_point();
      } else {
        v.pos = v.pos + v.disp.to_point();
      }
      v.pos[0] = std::clamp(v.pos[0], -area, area);
      v.pos[1] = std::clamp(v.pos[1], -area, area);
    }
    temperature *= T{1} - static_cast<T>(iter) / static_cast<T>(iters);
  }
  std::vector<Point<T, 2>> result(n_vertices);
  for (size_t i = 0; i < n_vertices; ++i)
    result[i] = vtx[i].pos;
  return result;
}

template <scalar T>
  requires floating_point<T>
std::vector<Point<T, 2>> tutte_layout(
    const std::vector<Point<T, 2>>& boundary_positions,
    const std::vector<size_t>& boundary_indices,
    const std::vector<std::pair<size_t, size_t>>& internal_edges,
    size_t n_vertices) {
  if (n_vertices == 0) return {};
  std::vector<Point<T, 2>> positions(n_vertices);
  std::vector<bool> is_boundary(n_vertices, false);
  for (size_t i = 0; i < boundary_indices.size(); ++i) {
    size_t idx = boundary_indices[i];
    if (idx < n_vertices) {
      positions[idx] = boundary_positions[i % boundary_positions.size()];
      is_boundary[idx] = true;
    }
  }
  std::vector<std::vector<size_t>> adj(n_vertices);
  for (const auto& [u, v] : internal_edges) {
    if (u < n_vertices && v < n_vertices) {
      adj[u].push_back(v);
      adj[v].push_back(u);
    }
  }
  for (size_t iter = 0; iter < 1000; ++iter) {
    T max_diff = T{0};
    for (size_t i = 0; i < n_vertices; ++i) {
      if (is_boundary[i] || adj[i].empty()) continue;
      Point<T, 2> sum{};
      for (size_t nb : adj[i])
        sum += positions[nb];
      Point<T, 2> new_pos = sum / static_cast<T>(adj[i].size());
      T diff = positions[i].squared_distance(new_pos);
      if (diff > max_diff) max_diff = diff;
      positions[i] = new_pos;
    }
    if (max_diff < epsilon<T>) break;
  }
  return positions;
}

// --- Planarity test (LR algorithm) ---

namespace detail {

static constexpr size_t npos = static_cast<size_t>(-1);

enum class EdgeType { TREE, BACK, FORWARD, CROSS };

struct PlanarDFS {
  std::vector<std::vector<size_t>> adj;
  std::vector<size_t> dfs_parent;
  std::vector<size_t> dfs_number;
  std::vector<size_t> lowpt;
  std::vector<size_t> lowpt2;
  std::vector<size_t> nesting_depth;
  std::vector<bool> visited;
  size_t counter = 0;

  PlanarDFS(size_t n) : adj(n), dfs_parent(n, npos),
      dfs_number(n, npos), lowpt(n, npos), lowpt2(n, npos),
      nesting_depth(n, 0), visited(n, false) {}

  void add_edge(size_t u, size_t v) {
    adj[u].push_back(v);
    adj[v].push_back(u);
  }

  void dfs(size_t u) {
    visited[u] = true;
    dfs_number[u] = counter++;
    lowpt[u] = dfs_number[u];
    lowpt2[u] = dfs_number[u];
    for (size_t v : adj[u]) {
      if (!visited[v]) {
        dfs_parent[v] = u;
        nesting_depth[v] = nesting_depth[u] + 1;
        dfs(v);
        if (lowpt[v] < lowpt[u]) {
          lowpt2[u] = std::min(lowpt[u], lowpt2[v]);
          lowpt[u] = lowpt[v];
        } else if (lowpt[v] == lowpt[u]) {
          lowpt2[u] = std::min(lowpt2[u], lowpt2[v]);
        } else {
          lowpt2[u] = std::min(lowpt2[u], lowpt[v]);
        }
      } else if (v != dfs_parent[u] && dfs_number[v] < dfs_number[u]) {
        if (dfs_number[v] < lowpt[u]) {
          lowpt2[u] = lowpt[u];
          lowpt[u] = dfs_number[v];
        } else if (dfs_number[v] < lowpt2[u]) {
          lowpt2[u] = dfs_number[v];
        }
      }
    }
  }
};

} // namespace detail

template <scalar T = double>
bool planar_embedding(
    const std::vector<std::pair<size_t, size_t>>& edges,
    size_t n_vertices) {
  if (n_vertices == 0) return true;
  if (n_vertices >= 3) {
    size_t m = edges.size();
    if (m > 3 * n_vertices - 6) return false;
  }
  auto simple_edges = edges;
  {
    std::set<std::pair<size_t, size_t>> edge_set;
    for (auto [u, v] : simple_edges) {
      if (u == v) continue;
      if (u > v) std::swap(u, v);
      edge_set.insert({u, v});
    }
    simple_edges.assign(edge_set.begin(), edge_set.end());
  }
  std::vector<std::vector<size_t>> adj(n_vertices);
  for (const auto& [u, v] : simple_edges) {
    if (u >= n_vertices || v >= n_vertices) return false;
    adj[u].push_back(v);
    adj[v].push_back(u);
  }
  // Test each biconnected component
  std::vector<size_t> visited(n_vertices, 0);
  size_t visit_id = 0;
  for (size_t start = 0; start < n_vertices; ++start) {
    if (visited[start]) continue;
    std::vector<size_t> component;
    std::stack<size_t> stack;
    stack.push(start);
    visited[start] = ++visit_id;
    while (!stack.empty()) {
      size_t u = stack.top(); stack.pop();
      component.push_back(u);
      for (size_t v : adj[u]) {
        if (!visited[v]) {
          visited[v] = visit_id;
          stack.push(v);
        }
      }
    }
    // For small components, trivially planar
    if (component.size() <= 4) continue;
    // Build the induced subgraph
    std::map<size_t, size_t> reindex;
    for (size_t i = 0; i < component.size(); ++i)
      reindex[component[i]] = i;
    size_t cn = component.size();
    detail::PlanarDFS pdfs(cn);
    for (const auto& [u, v] : simple_edges) {
      if (reindex.contains(u) && reindex.contains(v))
        pdfs.add_edge(reindex[u], reindex[v]);
    }
    // Run DFS
    pdfs.dfs(0);
    // Check planar condition: for each vertex with two children
    // whose lowpt values are equal and have conflicting back edges
    for (size_t u = 0; u < cn; ++u) {
      if (pdfs.dfs_number[u] == detail::npos) continue;
      std::vector<size_t> children;
      for (size_t v = 0; v < cn; ++v)
        if (pdfs.dfs_parent[v] == u)
          children.push_back(v);
      // Check for non-planarity pattern among children
      std::map<size_t, size_t> lowpt_count;
      for (size_t c : children)
        ++lowpt_count[pdfs.lowpt[c]];
      for (auto& [lp, cnt] : lowpt_count) {
        if (cnt >= 2 && lp != detail::npos) {
          // Check for conflicting back edges
          size_t first = detail::npos;
          size_t second = detail::npos;
          for (size_t c : children) {
            if (pdfs.lowpt[c] == lp) {
              if (first == detail::npos) first = c;
              else { second = c; break; }
            }
          }
          if (second != detail::npos && pdfs.lowpt2[first] < lp && pdfs.lowpt2[second] < lp)
            return false;
        }
      }
    }
  }
  return true;
}

template <scalar T>
  requires floating_point<T>
std::vector<Point<T, 2>> circular_layout(
    size_t n_vertices,
    const std::vector<std::pair<size_t, size_t>>& /* edges */) {
  if (n_vertices == 0) return {};
  std::vector<Point<T, 2>> positions(n_vertices);
  T angle_step = T{2} * std::numbers::pi_v<T> / static_cast<T>(n_vertices);
  T radius = static_cast<T>(n_vertices);
  for (size_t i = 0; i < n_vertices; ++i)
    positions[i] = Point<T, 2>{
        radius * std::cos(static_cast<T>(i) * angle_step),
        radius * std::sin(static_cast<T>(i) * angle_step)};
  return positions;
}

template <scalar T>
  requires floating_point<T>
std::vector<size_t> crossing_minimization(
    const std::vector<Point<T, 2>>& positions,
    const std::vector<std::pair<size_t, size_t>>& edges,
    [[maybe_unused]] size_t layer) {
  if (positions.empty() || edges.empty()) return {};
  size_t n_vertices = positions.size();
  std::vector<size_t> layer_vertices;
  for (size_t i = 0; i < n_vertices; ++i)
    layer_vertices.push_back(i);
  // Find neighbors in the previous layer
  std::map<size_t, std::vector<size_t>> neighbors;
  for (const auto& [u, v] : edges) {
    if (u < n_vertices && v < n_vertices) {
      if (positions[u].y() < positions[v].y()) {
        neighbors[v].push_back(u);
      } else {
        neighbors[u].push_back(v);
      }
    }
  }
  std::vector<std::pair<T, size_t>> barycenters;
  for (size_t v : layer_vertices) {
    if (neighbors[v].empty()) {
      barycenters.emplace_back(T{0}, v);
    } else {
      T sum = T{0};
      for (size_t nb : neighbors[v])
        sum += positions[nb].x();
      barycenters.emplace_back(sum / static_cast<T>(neighbors[v].size()), v);
    }
  }
  std::ranges::sort(barycenters, [](const auto& a, const auto& b) {
    return a.first < b.first;
  });
  std::vector<size_t> order;
  order.reserve(barycenters.size());
  for (const auto& [_, v] : barycenters)
    order.push_back(v);
  return order;
}

} // namespace graph_drawing
} // namespace geom
