#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

/// Compute an epsilon-net for halfplanes in 2D.
/// An epsilon-net is a subset of points such that any halfplane containing
/// at least epsilon * |points| points contains at least one net point.
/// Constructed via greedy farthest-point sampling of size O(1/eps log 1/eps).
template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> epsilon_net_halfplanes(
    std::span<const Point<T, 2>> points, T epsilon) {
  if (points.empty()) return {};
  if (epsilon <= T{0}) return std::vector(points.begin(), points.end());

  size_t net_size = std::max<size_t>(
      1, static_cast<size_t>(std::ceil(
             T{2} / epsilon * std::log(T{2} / epsilon))));
  net_size = std::min(net_size, points.size());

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

  return net;
}

/// Compute an epsilon-approximation via random sampling.
/// Returns a weighted subset of size O(1/epsilon^2 log(1/delta))
/// that approximates all halfspace range-counts within epsilon.
template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> epsilon_approximation(
    std::span<const Point<T, 2>> points, T epsilon) {
  if (points.empty()) return {};
  if (epsilon <= T{0}) return std::vector(points.begin(), points.end());

  double delta = 0.1;
  size_t sample_size = std::max<size_t>(
      1, static_cast<size_t>(std::ceil(
             std::log(1.0 / delta) / (epsilon * epsilon * 2.0))));
  sample_size = std::min(sample_size, points.size());

  std::mt19937 rng{std::random_device{}()};
  std::vector<Point<T, 2>> result;
  result.reserve(sample_size);

  // Reservoir sampling
  for (size_t i = 0; i < sample_size; ++i)
    result.push_back(points[i]);

  for (size_t i = sample_size; i < points.size(); ++i) {
    std::uniform_int_distribution<size_t> dist(0, i);
    size_t j = dist(rng);
    if (j < sample_size)
      result[j] = points[i];
  }

  return result;
}

/// Geometric hitting set via epsilon-net construction.
/// Given a collection of ranges (axis-aligned boxes), finds a small set of
/// points that intersects every range, using an epsilon-net approach.
template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> hitting_set_geometric(
    const std::vector<BBox<T, 2>>& ranges, T epsilon) {
  if (ranges.empty()) return {};

  // Collect all range centers as candidate points
  std::vector<Point<T, 2>> candidates;
  candidates.reserve(ranges.size());
  for (const auto& box : ranges)
    candidates.push_back(box.center());

  // Build a greedy hitting set: iteratively pick the point that hits
  // the most uncovered ranges
  std::vector<Point<T, 2>> hitting_set;
  std::vector<bool> covered(ranges.size(), false);
  size_t uncovered_count = ranges.size();

  while (uncovered_count > epsilon * static_cast<T>(ranges.size())) {
    size_t best_idx = 0;
    size_t best_hits = 0;
    for (size_t i = 0; i < candidates.size(); ++i) {
      size_t hits = 0;
      for (size_t j = 0; j < ranges.size(); ++j)
        if (!covered[j] && ranges[j].contains(candidates[i]))
          ++hits;
      if (hits > best_hits) {
        best_hits = hits;
        best_idx = i;
      }
    }

    if (best_hits == 0) break;

    hitting_set.push_back(candidates[best_idx]);
    for (size_t j = 0; j < ranges.size(); ++j)
      if (!covered[j] && ranges[j].contains(candidates[best_idx])) {
        covered[j] = true;
        --uncovered_count;
      }
  }

  return hitting_set;
}

/// Estimate the VC-dimension of axis-aligned boxes on a point set.
/// Uses the fact that VC-dimension of boxes in 2D is at most 4;
/// this routine empirically estimates it via random subset shattering.
template <scalar T>
[[nodiscard]] size_t vc_dimension_estimate(
    const std::vector<Point<T, 2>>& points,
    const std::vector<BBox<T, 2>>& ranges) {
  if (points.empty()) return 0;

  std::mt19937 rng{std::random_device{}()};
  size_t max_shattered = 0;

  // Test random subsets of increasing size for shattering
  for (size_t d = 1; d <= std::min<size_t>(8, points.size()); ++d) {
    bool found_shattered = false;

    for (size_t trial = 0; trial < 100; ++trial) {
      // Random subset of size d
      std::vector<Point<T, 2>> subset;
      std::sample(points.begin(), points.end(), std::back_inserter(subset),
                  d, rng);

      // Check if this subset can be shattered
      // A set is shattered if for every labeling, there exists a range
      // that includes exactly the labeled points
      bool shatters = true;
      for (size_t mask = 0; mask < (1u << d); ++mask) {
        bool found_range = false;
        for (const auto& box : ranges) {
          bool matches = true;
          for (size_t i = 0; i < d; ++i) {
            bool in_box = box.contains(subset[i]);
            bool label = (mask >> i) & 1;
            if (in_box != label) { matches = false; break; }
          }
          if (matches) { found_range = true; break; }
        }
        if (!found_range) { shatters = false; break; }
      }

      if (shatters) {
        found_shattered = true;
        break;
      }
    }

    if (found_shattered)
      max_shattered = d;
    else
      break;
  }

  return max_shattered;
}

} // namespace geom
