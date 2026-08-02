#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <memory>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace geom {

namespace detail {

template <scalar T>
[[nodiscard]] bool segments_intersect_excluding_endpoints(
    const Segment<T, 2>& s1, const Segment<T, 2>& s2) {
  auto o1 = orientation(s1.a(), s1.b(), s2.a());
  auto o2 = orientation(s1.a(), s1.b(), s2.b());
  auto o3 = orientation(s2.a(), s2.b(), s1.a());
  auto o4 = orientation(s2.a(), s2.b(), s1.b());

  if (o1 == T{0} && o2 == T{0} && o3 == T{0} && o4 == T{0})
    return false;

  return (o1 > T{0}) != (o2 > T{0}) && (o3 > T{0}) != (o4 > T{0});
}

template <scalar T>
[[nodiscard]] bool are_visible(
    const Point<T, 2>& a, size_t a_poly, size_t a_idx,
    const Point<T, 2>& b, size_t b_poly, size_t b_idx,
    std::span<const Polygon<T>> obstacles) {
  if (a == b) return false;
  static constexpr size_t np = std::numeric_limits<size_t>::max();

  Vector<T, 2> ab(a, b);
  T ab_len_sq = ab.squared_norm();

  for (size_t pi = 0; pi < obstacles.size(); ++pi) {
    const auto& poly = obstacles[pi];
    size_t n = poly.size();

    for (size_t vi = 0; vi < n; ++vi) {
      const auto& v = poly[vi];
      if (v == a || v == b) continue;
      if (orientation(a, b, v) != T{0}) continue;
      Vector<T, 2> av(a, v);
      T dot = av.dot(ab);
      if (dot > T{0} && dot < ab_len_sq)
        return false;
    }

    for (size_t ei = 0; ei < n; ++ei) {
      auto edge = poly.edge(ei);

      if (edge.a() == a || edge.a() == b ||
          edge.b() == a || edge.b() == b)
        continue;

      if (a_poly != np && b_poly != np && a_poly == pi && b_poly == pi) {
        bool adj = (a_idx == ei && b_idx == (ei + 1) % n) ||
                   (b_idx == ei && a_idx == (ei + 1) % n);
        if (adj) continue;
      }

      Segment<T, 2> seg(a, b);
      if (segments_intersect_excluding_endpoints(seg, edge))
        return false;
    }

    if (a_poly != np && b_poly != np && a_poly == pi && b_poly == pi) {
      bool adjacent = a_idx == (b_idx + 1) % n || b_idx == (a_idx + 1) % n;
      if (!adjacent) {
        Point<T, 2> mid = (a + b) / T{2};
        if (poly.contains(mid))
          return false;
      }
    }
  }
  return true;
}

} // namespace detail

template <scalar T>
class VisibilityGraph {
  struct Edge {
    size_t target;
    T weight;
  };

  std::vector<Point<T, 2>> vertices_;
  std::vector<std::vector<Edge>> adj_;
  std::unordered_map<Point<T, 2>, size_t> vertex_index_;

  size_t add_vertex(const Point<T, 2>& p) {
    auto it = vertex_index_.find(p);
    if (it != vertex_index_.end()) return it->second;
    size_t idx = vertices_.size();
    vertices_.push_back(p);
    adj_.emplace_back();
    vertex_index_[p] = idx;
    return idx;
  }

  void add_edge(size_t i, size_t j, T w) {
    adj_[i].push_back({j, w});
    adj_[j].push_back({i, w});
  }

  [[nodiscard]] std::vector<size_t> reconstruct_path(
      const std::vector<size_t>& prev, size_t start, size_t goal) const {
    std::vector<size_t> path;
    for (size_t v = goal; v != start; v = prev[v])
      path.push_back(v);
    path.push_back(start);
    std::ranges::reverse(path);
    return path;
  }

public:
  void compute(std::span<const Polygon<T>> obstacles) {
    vertices_.clear();
    adj_.clear();
    vertex_index_.clear();

    struct VertexInfo {
      size_t poly_idx;
      size_t vert_idx;
    };
    std::vector<VertexInfo> vert_info;

    for (size_t pi = 0; pi < obstacles.size(); ++pi) {
      const auto& poly = obstacles[pi];
      for (size_t vi = 0; vi < poly.size(); ++vi) {
        size_t idx = add_vertex(poly[vi]);
        if (idx == vert_info.size())
          vert_info.push_back({pi, vi});
      }
    }

    size_t n = vertices_.size();

    for (size_t i = 0; i < n; ++i) {
      for (size_t j = i + 1; j < n; ++j) {
        if (detail::are_visible(
                vertices_[i], vert_info[i].poly_idx, vert_info[i].vert_idx,
                vertices_[j], vert_info[j].poly_idx, vert_info[j].vert_idx,
                obstacles)) {
          add_edge(i, j, vertices_[i].distance(vertices_[j]));
        }
      }

      auto& poly = obstacles[vert_info[i].poly_idx];
      size_t vi = vert_info[i].vert_idx;
      size_t next = (vi + 1) % poly.size();
      size_t prev_vi = (vi == 0) ? poly.size() - 1 : vi - 1;

      auto find_idx = [&](size_t pv) -> std::optional<size_t> {
        for (size_t k = 0; k < n; ++k)
          if (vert_info[k].poly_idx == vert_info[i].poly_idx &&
              vert_info[k].vert_idx == pv)
            return k;
        return std::nullopt;
      };

      auto adj_next = find_idx(next);
      auto adj_prev = find_idx(prev_vi);
      if (adj_next && i < *adj_next)
        add_edge(i, *adj_next, vertices_[i].distance(vertices_[*adj_next]));
      if (adj_prev && i < *adj_prev)
        add_edge(i, *adj_prev, vertices_[i].distance(vertices_[*adj_prev]));
    }
  }

  [[nodiscard]] std::vector<Point<T, 2>> shortest_path(
      const Point<T, 2>& start, const Point<T, 2>& goal,
      std::span<const Polygon<T>> obstacles) {
    if (vertices_.empty()) return {};
    static constexpr size_t np = std::numeric_limits<size_t>::max();

    bool start_new = vertex_index_.count(start) == 0;
    size_t s = add_vertex(start);
    if (start_new) {
      for (size_t i = 0; i < vertices_.size() - 1; ++i)
        if (detail::are_visible(start, np, 0, vertices_[i], np, 0, obstacles))
          add_edge(s, i, start.distance(vertices_[i]));
    }

    bool goal_new = vertex_index_.count(goal) == 0;
    size_t g = add_vertex(goal);
    if (goal_new) {
      for (size_t i = 0; i < vertices_.size() - 1; ++i)
        if (detail::are_visible(goal, np, 0, vertices_[i], np, 0, obstacles))
          add_edge(g, i, goal.distance(vertices_[i]));
    }

    return astar(s, g);
  }

  [[nodiscard]] std::vector<Point<T, 2>> astar(size_t start, size_t goal) const {
    size_t n = vertices_.size();
    std::vector<T> g(n, std::numeric_limits<T>::max());
    std::vector<size_t> prev(n, std::numeric_limits<size_t>::max());
    std::vector<bool> visited(n, false);

    using State = std::pair<T, size_t>;
    std::priority_queue<State, std::vector<State>, std::greater<>> pq;

    auto heuristic = [&](size_t i) {
      return vertices_[i].distance(vertices_[goal]);
    };

    g[start] = T{0};
    pq.push({heuristic(start), start});

    while (!pq.empty()) {
      auto [f, u] = pq.top();
      pq.pop();

      if (u == goal) break;
      if (visited[u]) continue;
      visited[u] = true;

      for (const auto& e : adj_[u]) {
        T new_g = g[u] + e.weight;
        if (new_g < g[e.target]) {
          g[e.target] = new_g;
          prev[e.target] = u;
          pq.push({new_g + heuristic(e.target), e.target});
        }
      }
    }

    if (prev[goal] == std::numeric_limits<size_t>::max()) return {};

    auto idx_path = reconstruct_path(prev, start, goal);
    std::vector<Point<T, 2>> path;
    path.reserve(idx_path.size());
    for (auto idx : idx_path)
      path.push_back(vertices_[idx]);
    return path;
  }

  [[nodiscard]] std::vector<Point<T, 2>> dijkstra(size_t start, size_t goal) const {
    size_t n = vertices_.size();
    std::vector<T> dist(n, std::numeric_limits<T>::max());
    std::vector<size_t> prev(n, std::numeric_limits<size_t>::max());

    using State = std::pair<T, size_t>;
    std::priority_queue<State, std::vector<State>, std::greater<>> pq;

    dist[start] = T{0};
    pq.push({T{0}, start});

    while (!pq.empty()) {
      auto [d, u] = pq.top();
      pq.pop();

      if (d > dist[u]) continue;
      if (u == goal) break;

      for (const auto& e : adj_[u]) {
        T nd = d + e.weight;
        if (nd < dist[e.target]) {
          dist[e.target] = nd;
          prev[e.target] = u;
          pq.push({nd, e.target});
        }
      }
    }

    if (prev[goal] == std::numeric_limits<size_t>::max()) return {};

    auto idx_path = reconstruct_path(prev, start, goal);
    std::vector<Point<T, 2>> path;
    path.reserve(idx_path.size());
    for (auto idx : idx_path)
      path.push_back(vertices_[idx]);
    return path;
  }

  [[nodiscard]] const auto& vertices() const noexcept { return vertices_; }
  [[nodiscard]] const auto& adjacency() const noexcept { return adj_; }
};

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> funnel_algorithm(
    std::span<const Point<T, 2>> left_chain,
    std::span<const Point<T, 2>> right_chain) {
  size_t L = left_chain.size();
  size_t R = right_chain.size();

  if (L < 2 || R < 2) return {};
  if (left_chain[0] != right_chain[0]) return {};
  if (left_chain[L - 1] != right_chain[R - 1]) return {};

  auto equalized_left = std::vector(left_chain.begin(), left_chain.end());
  auto equalized_right = std::vector(right_chain.begin(), right_chain.end());

  while (equalized_left.size() < equalized_right.size())
    equalized_left.insert(equalized_left.end() - 1, equalized_left[equalized_left.size() - 2]);
  while (equalized_right.size() < equalized_left.size())
    equalized_right.insert(equalized_right.end() - 1, equalized_right[equalized_right.size() - 2]);

  size_t n = equalized_left.size();
  const auto& left = equalized_left;
  const auto& right = equalized_right;

  std::vector<Point<T, 2>> path;
  path.push_back(left[0]);

  std::deque<Point<T, 2>> left_funnel;
  std::deque<Point<T, 2>> right_funnel;
  left_funnel.push_back(left[0]);
  right_funnel.push_back(left[0]);

  for (size_t i = 1; i < n - 1; ++i) {
    const auto& lp = left[i];
    const auto& rp = right[i];

    if (lp != left_funnel.back()) {
      while (left_funnel.size() >= 2) {
        auto it = left_funnel.end();
        if (orientation(*(it - 2), *(it - 1), lp) >= T{0})
          left_funnel.pop_back();
        else break;
      }

      if (right_funnel.size() >= 2 &&
          orientation(path.back(), right_funnel.back(), lp) >= T{0}) {
        path.push_back(right_funnel.back());
        left_funnel.clear();
        right_funnel.clear();
        left_funnel.push_back(path.back());
        right_funnel.push_back(path.back());
        if (lp != path.back())
          left_funnel.push_back(lp);
        continue;
      }

      left_funnel.push_back(lp);
    }

    if (rp != right_funnel.back()) {
      while (right_funnel.size() >= 2) {
        auto it = right_funnel.end();
        if (orientation(*(it - 2), *(it - 1), rp) <= T{0})
          right_funnel.pop_back();
        else break;
      }

      if (left_funnel.size() >= 2 &&
          orientation(path.back(), left_funnel.back(), rp) <= T{0}) {
        path.push_back(left_funnel.back());
        left_funnel.clear();
        right_funnel.clear();
        left_funnel.push_back(path.back());
        right_funnel.push_back(path.back());
        if (rp != path.back())
          right_funnel.push_back(rp);
        continue;
      }

      right_funnel.push_back(rp);
    }
  }

  if (path.back() != left[n - 1])
    path.push_back(left[n - 1]);
  return path;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> shortest_path_in_polygon(
    const Polygon<T>& polygon,
    const Point<T, 2>& start,
    const Point<T, 2>& goal) {
  size_t s_idx = std::numeric_limits<size_t>::max();
  size_t g_idx = std::numeric_limits<size_t>::max();
  for (size_t i = 0; i < polygon.size(); ++i) {
    if (polygon[i] == start) s_idx = i;
    if (polygon[i] == goal) g_idx = i;
  }
  if (s_idx == std::numeric_limits<size_t>::max() ||
      g_idx == std::numeric_limits<size_t>::max())
    return {};

  std::vector<Point<T, 2>> left_chain;
  std::vector<Point<T, 2>> right_chain;

  for (size_t i = s_idx; ; i = (i + 1) % polygon.size()) {
    left_chain.push_back(polygon[i]);
    if (i == g_idx) break;
  }

  for (size_t i = s_idx; ; i = (i == 0 ? polygon.size() - 1 : i - 1)) {
    right_chain.push_back(polygon[i]);
    if (i == g_idx) break;
  }

  return funnel_algorithm<T>(left_chain, right_chain);
}

} // namespace geom
