#pragma once

#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/core/concepts.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] std::vector<std::array<size_t, 3>> ball_pivoting(
    std::span<const Point<T, 3>> points, T radius) {
  if (points.size() < 3) return {};

  std::vector<std::array<size_t, 3>> triangles;
  std::vector<bool> used(points.size(), false);

  const T r2 = T{4} * radius * radius;

  auto circumradius = [](const Point<T, 3>& a, const Point<T, 3>& b,
                          const Point<T, 3>& c) -> T {
    auto ab = b - a, ac = c - a, bc = c - b;
    T ab_len = ab.norm(), ac_len = ac.norm(), bc_len = bc.norm();
    T s = (ab_len + ac_len + bc_len) / T{2};
    T area2 = s * (s - ab_len) * (s - ac_len) * (s - bc_len);
    if (area2 <= T{0}) return std::numeric_limits<T>::max();
    return (ab_len * ac_len * bc_len) / (T{4} * std::sqrt(area2));
  };

  auto valid_triangle = [&](size_t i, size_t j, size_t k) -> bool {
    if (points[i].squared_distance(points[j]) > r2) return false;
    if (points[i].squared_distance(points[k]) > r2) return false;
    if (points[j].squared_distance(points[k]) > r2) return false;
    T cr = circumradius(points[i], points[j], points[k]);
    return cr <= radius + epsilon<T>;
  };

  for (size_t i = 0; i + 2 < points.size(); ++i)
    for (size_t j = i + 1; j + 1 < points.size(); ++j)
      if (valid_triangle(i, j, points[j + 1])) {
        triangles.push_back({i, j, j + 1});
        used[i] = used[j] = used[j + 1] = true;
        goto seed_found;
      }
  seed_found:;

  std::vector<std::array<size_t, 3>> frontiers = triangles;
  while (!frontiers.empty()) {
    auto tri = frontiers.back();
    frontiers.pop_back();

    for (size_t e = 0; e < 3; ++e) {
      size_t v0 = tri[e];
      size_t v1 = tri[(e + 1) % 3];
      size_t opp = tri[(e + 2) % 3];

      size_t best_k = std::numeric_limits<size_t>::max();
      for (size_t k = 0; k < points.size(); ++k) {
        if (k == v0 || k == v1 || k == opp) continue;
        if (!valid_triangle(v0, v1, k)) continue;

        auto n_cur = cross(points[v1] - points[v0], points[opp] - points[v0]);
        auto n_cand = cross(points[v1] - points[v0], points[k] - points[v0]);
        if (n_cur.dot(n_cand) < T{0}) continue;

        best_k = k;
        break;
      }

      if (best_k != std::numeric_limits<size_t>::max()) {
        std::array<size_t, 3> new_tri{v0, v1, best_k};
        if (std::ranges::find(triangles, new_tri) == triangles.end()) {
          triangles.push_back(new_tri);
          frontiers.push_back(new_tri);
        }
      }
    }
  }

  return triangles;
}

template <scalar T>
[[nodiscard]] std::vector<Segment<T, 2>> crust_reconstruction(
    std::span<const Point<T, 2>> points) {
  if (points.size() < 3) return {};

  std::vector<Segment<T, 2>> edges;

  for (size_t i = 0; i < points.size(); ++i) {
    std::vector<std::pair<T, size_t>> dists;
    dists.reserve(points.size() - 1);
    for (size_t j = 0; j < points.size(); ++j)
      if (i != j)
        dists.emplace_back(points[i].squared_distance(points[j]), j);

    std::ranges::nth_element(dists, dists.begin() + 2,
                             [](auto& a, auto& b) { return a.first < b.first; });

    for (size_t r = 0; r < std::min(size_t{2}, dists.size()); ++r) {
      size_t j = dists[r].second;
      if (j > i) edges.emplace_back(points[i], points[j]);
    }
  }

  return edges;
}

template <scalar T>
[[nodiscard]] std::vector<std::array<size_t, 3>> greedy_surface_triangulation(
    std::span<const Point<T, 3>> points) {
  if (points.size() < 3) return {};

  std::vector<std::array<size_t, 3>> triangles;
  std::vector<bool> used(points.size(), false);

  size_t si = 0, sj = 1, sk = 2;
  T best_area = std::numeric_limits<T>::max();
  for (size_t i = 0; i + 2 < points.size(); ++i)
    for (size_t j = i + 1; j + 1 < points.size(); ++j)
      for (size_t k = j + 1; k < points.size(); ++k) {
        T area = cross(points[j] - points[i], points[k] - points[i]).norm();
        if (area > T{0} && area < best_area) {
          best_area = area;
          si = i; sj = j; sk = k;
        }
      }

  triangles.push_back({si, sj, sk});
  used[si] = used[sj] = used[sk] = true;

  for (size_t v = 0; v < points.size(); ++v) {
    if (used[v]) continue;

    size_t best_t = std::numeric_limits<size_t>::max();
    size_t best_e0 = 0, best_e1 = 0;

    for (size_t t = 0; t < triangles.size(); ++t) {
      for (size_t e = 0; e < 3; ++e) {
        size_t v0 = triangles[t][e];
        size_t v1 = triangles[t][(e + 1) % 3];
        auto cross_val = cross(points[v1] - points[v0], points[v] - points[v0]);
        if (cross_val.norm() > T{0}) {
          best_t = t;
          best_e0 = v0;
          best_e1 = v1;
          goto found;
        }
      }
    }
    found:
    if (best_t != std::numeric_limits<size_t>::max()) {
      used[v] = true;
      triangles.push_back({best_e0, best_e1, v});
    }
  }

  return triangles;
}

template <scalar T>
[[nodiscard]] Point<T, 3> mls_projection(
    const Point<T, 3>& query,
    std::span<const Point<T, 3>> points,
    T radius) {
  if (points.empty()) return query;

  T sum_w = T{0};
  Point<T, 3> weighted_sum{T{0}};
  const T r2 = radius * radius;

  for (const auto& p : points) {
    T d2 = query.squared_distance(p);
    if (d2 > r2) continue;
    if (d2 < epsilon<T>) return p;
    T w = std::exp(-d2 / r2);
    sum_w += w;
    weighted_sum += p * w;
  }

  if (sum_w <= T{0}) return query;
  return weighted_sum / sum_w;
}

} // namespace geom
