#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <numeric>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

/// Random sample without replacement of size k from points.
template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> random_sample(
    std::span<const Point<T, 2>> points, size_t k) {
  if (k >= points.size())
    return std::vector(points.begin(), points.end());
  std::vector<Point<T, 2>> result(points.begin(), points.end());
  std::mt19937 rng{std::random_device{}()};
  for (size_t i = 0; i < k; ++i) {
    std::uniform_int_distribution<size_t> dist(i, result.size() - 1);
    size_t j = dist(rng);
    std::swap(result[i], result[j]);
  }
  result.resize(k);
  return result;
}

/// Fisher-Yates shuffle returning a uniformly random permutation.
template <typename ItemT>
[[nodiscard]] std::vector<ItemT> random_permutation(std::span<const ItemT> items) {
  std::vector<ItemT> result(items.begin(), items.end());
  std::mt19937 rng{std::random_device{}()};
  for (size_t i = result.size(); i > 1; --i) {
    std::uniform_int_distribution<size_t> dist(0, i - 1);
    size_t j = dist(rng);
    std::swap(result[i - 1], result[j]);
  }
  return result;
}

/// Randomized incremental convex hull (2D).
/// Randomly permutes the input, then inserts points one-by-one,
/// maintaining the convex hull and updating it via tangent-finding.
/// Expected O(n log n) time.
template <scalar T>
[[nodiscard]] Polygon<T> random_incremental_hull(
    std::span<const Point<T, 2>> points) {
  if (points.size() < 3) return Polygon<T>{};

  // Random permutation and dedup
  std::vector<Point<T, 2>> pts(points.begin(), points.end());
  std::mt19937 rng{std::random_device{}()};
  std::ranges::shuffle(pts, rng);
  std::ranges::sort(pts);
  auto [fe, le] = std::ranges::unique(pts);
  pts.erase(fe, le);
  if (pts.size() < 3) return Polygon<T>{};
  std::ranges::shuffle(pts, rng);

  // Find 3 non-collinear points for the initial triangle
  size_t idx = 2;
  while (idx < pts.size() && orientation(pts[0], pts[1], pts[idx]) == T{0})
    ++idx;
  if (idx >= pts.size()) return Polygon<T>{};

  if (orientation(pts[0], pts[1], pts[idx]) < T{0})
    std::swap(pts[1], pts[idx]);

  // Build CCW triangle
  std::vector<Point<T, 2>> hull = {pts[0], pts[1], pts[idx]};

  // Gather remaining points
  std::vector<Point<T, 2>> remaining;
  remaining.reserve(pts.size() - 3);
  for (size_t i = 0; i < pts.size(); ++i)
    if (i != 0 && i != 1 && i != idx)
      remaining.push_back(pts[i]);

  for (const auto& p : remaining) {
    // Quick inside check
    bool outside = false;
    for (size_t i = 0; i < hull.size(); ++i) {
      if (orientation(hull[i], hull[(i + 1) % hull.size()], p) > T{0}) {
        outside = true;
        break;
      }
    }
    if (!outside) continue;

    size_t n = hull.size();

    // Right tangent: edge (i-1,i) invisible, edge (i,i+1) visible
    size_t right = 0;
    for (size_t i = 0; i < n; ++i) {
      T o_prev = orientation(hull[(i + n - 1) % n], hull[i], p);
      T o_next = orientation(hull[i], hull[(i + 1) % n], p);
      if (o_prev <= T{0} && o_next > T{0}) {
        right = i;
        break;
      }
    }

    // Left tangent: edge (i-1,i) visible, edge (i,i+1) invisible
    size_t left = 0;
    for (size_t i = 0; i < n; ++i) {
      T o_prev = orientation(hull[(i + n - 1) % n], hull[i], p);
      T o_next = orientation(hull[i], hull[(i + 1) % n], p);
      if (o_prev > T{0} && o_next <= T{0}) {
        left = i;
        break;
      }
    }

    // Build new hull: p, then right → left CCW
    std::vector<Point<T, 2>> new_hull;
    new_hull.push_back(p);
    for (size_t i = right;; i = (i + 1) % n) {
      new_hull.push_back(hull[i]);
      if (i == left) break;
    }
    hull = std::move(new_hull);
  }

  return Polygon<T>{std::move(hull)};
}

/// Derandomized halfspace range counting via epsilon-net approximation.
/// Given a set of points and query points (halfspace directions),
/// returns for each query the index of a point in the epsilon-net
/// that approximates the count.
template <scalar T>
[[nodiscard]] std::vector<size_t> derandomized_halfspace_range(
    const std::vector<Point<T, 2>>& points,
    const std::vector<Point<T, 2>>& queries) {
  if (points.empty() || queries.empty()) return {};

  T eps = T{1} / std::sqrt(static_cast<T>(points.size()));
  size_t net_size = std::max<size_t>(
      1, static_cast<size_t>(std::ceil(T{4} / eps * std::log(T{4} / eps))));
  net_size = std::min(net_size, points.size());

  // Build a low-discrepancy (derandomized) net via greedy separation
  std::vector<Point<T, 2>> net;
  net.reserve(net_size);
  net.push_back(points[0]);

  std::vector<T> min_dist(points.size(), std::numeric_limits<T>::max());
  for (size_t i = 1; i < points.size(); ++i)
    min_dist[i] = points[0].squared_distance(points[i]);

  while (net.size() < net_size) {
    auto it = std::ranges::max_element(min_dist);
    if (*it <= T{0}) break;
    size_t farthest = static_cast<size_t>(it - min_dist.begin());
    net.push_back(points[farthest]);
    for (size_t i = 0; i < points.size(); ++i) {
      T d = points[farthest].squared_distance(points[i]);
      if (d < min_dist[i]) min_dist[i] = d;
    }
  }

  // For each query, return the net point with the largest dot product
  // (points in a halfspace in direction of the query)
  std::vector<size_t> result;
  result.reserve(queries.size());
  for (const auto& q : queries) {
    size_t best_idx = 0;
    T best_dot = net[0].dot(q);
    for (size_t i = 1; i < net.size(); ++i) {
      T d = net[i].dot(q);
      if (d > best_dot) {
        best_dot = d;
        best_idx = i;
      }
    }
    result.push_back(best_idx);
  }

  return result;
}

} // namespace geom
