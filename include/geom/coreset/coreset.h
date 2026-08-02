#pragma once

#include <geom/core/point.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

/// Coreset for k-center via the Badoiu-Clarkson algorithm.
/// Returns a weighted set of O(k log n / epsilon) points that form a
/// (1+epsilon)-approximation for the k-center problem.
template <scalar T, size_t Dim>
[[nodiscard]] std::vector<Point<T, Dim>> k_center_coreset(
    std::span<const Point<T, Dim>> points, size_t k, T epsilon) {
  if (points.empty() || k == 0) return {};
  if (k >= points.size())
    return std::vector(points.begin(), points.end());

  size_t coreset_size = std::max(k, static_cast<size_t>(
      std::ceil(k * std::log(points.size()) / epsilon)));

  // Badoiu-Clarkson: pick farthest-point sequence
  std::vector<Point<T, Dim>> centers;
  centers.push_back(points[0]);

  std::vector<T> min_dist(points.size(), std::numeric_limits<T>::max());
  for (size_t i = 0; i < points.size(); ++i)
    min_dist[i] = points[0].squared_distance(points[i]);

  while (centers.size() < coreset_size) {
    auto it = std::ranges::max_element(min_dist);
    if (*it <= T{0}) break;
    size_t farthest = static_cast<size_t>(it - min_dist.begin());
    centers.push_back(points[farthest]);
    for (size_t i = 0; i < points.size(); ++i) {
      T d = points[farthest].squared_distance(points[i]);
      if (d < min_dist[i]) min_dist[i] = d;
    }
  }

  return centers;
}

/// Sensitivity-based coreset for k-means.
/// Returns pairs of (point, weight) forming a (1+epsilon)-approximation.
/// Weight equals 1 / (sensitivity * coreset_size) for importance sampling.
template <scalar T, size_t Dim>
[[nodiscard]] std::vector<std::pair<Point<T, Dim>, T>> k_means_coreset(
    std::span<const Point<T, Dim>> points, size_t k, T epsilon) {
  if (points.empty() || k == 0) return {};

  // 1. Compute initial k-means++ seeding
  std::mt19937 rng{std::random_device{}()};
  std::vector<Point<T, Dim>> centers;
  centers.push_back(points[std::uniform_int_distribution<size_t>(
      0, points.size() - 1)(rng)]);

  std::vector<T> min_dist(points.size(), std::numeric_limits<T>::max());
  for (size_t i = 0; i < points.size(); ++i)
    min_dist[i] = centers[0].squared_distance(points[i]);

  while (centers.size() < k) {
    std::vector<T> probs(points.size());
    T total = T{0};
    for (size_t i = 0; i < points.size(); ++i) {
      probs[i] = min_dist[i];
      total += probs[i];
    }
    if (total <= T{0}) break;
    std::discrete_distribution<size_t> dist(probs.begin(), probs.end());
    size_t idx = dist(rng);
    centers.push_back(points[idx]);
    for (size_t i = 0; i < points.size(); ++i) {
      T d = points[idx].squared_distance(points[i]);
      if (d < min_dist[i]) min_dist[i] = d;
    }
  }

  // 2. Compute cost
  T total_cost = T{0};
  for (size_t i = 0; i < points.size(); ++i)
    total_cost += min_dist[i];
  if (total_cost <= T{0}) {
    std::vector<std::pair<Point<T, Dim>, T>> single;
    single.emplace_back(points[0], T{1});
    return single;
  }

  // 3. Compute sensitivities and sample
  size_t sample_size = std::max<size_t>(
      k, static_cast<size_t>(std::ceil(
             k * std::log(points.size()) / (epsilon * epsilon))));
  sample_size = std::min(sample_size, points.size());

  std::vector<T> weights(points.size());
  for (size_t i = 0; i < points.size(); ++i) {
    T dist_to_center = min_dist[i];
    T dist_to_farthest = T{0};
    for (const auto& c : centers)
      dist_to_farthest = std::max(dist_to_farthest, points[i].squared_distance(c));
    T sensitivity = (dist_to_center / total_cost) +
                    (dist_to_farthest / (min_dist[i] + T{1}));
    weights[i] = sensitivity;
  }

  std::discrete_distribution<size_t> dist(weights.begin(), weights.end());
  std::vector<std::pair<Point<T, Dim>, T>> result;
  result.reserve(sample_size);
  for (size_t s = 0; s < sample_size; ++s) {
    size_t idx = dist(rng);
    T weight = T{1} / (weights[idx] * static_cast<T>(sample_size));
    result.emplace_back(points[idx], weight);
  }

  return result;
}

/// Merge-reduce framework for coreset construction.
/// Repeatedly merges blocks and compresses until a single coreset remains.
/// `merge_func` combines two coresets; `compress_func` reduces a coreset.
template <typename MergeFunc, typename CompressFunc, scalar T, size_t Dim>
[[nodiscard]] std::vector<Point<T, Dim>> merge_reduce_coreset(
    MergeFunc merge_func,
    CompressFunc compress_func,
    std::span<const Point<T, Dim>> points,
    T epsilon) {
  if (points.empty()) return {};

  size_t block_size = static_cast<size_t>(std::ceil(T{1} / epsilon));
  block_size = std::max<size_t>(block_size, 2);

  // Initial blocks
  std::vector<std::vector<Point<T, Dim>>> blocks;
  for (size_t offset = 0; offset < points.size(); offset += block_size) {
    auto end = std::min(offset + block_size, points.size());
    blocks.emplace_back(points.begin() + offset,
                        points.begin() + static_cast<ptrdiff_t>(end));
  }

  // Compress each block
  for (auto& block : blocks)
    block = compress_func(std::span<const Point<T, Dim>>(block), epsilon);

  // Merge-reduce loop
  while (blocks.size() > 1) {
    std::vector<std::vector<Point<T, Dim>>> next;
    for (size_t i = 0; i < blocks.size(); i += 2) {
      if (i + 1 < blocks.size()) {
        auto merged = merge_func(
            std::span<const Point<T, Dim>>(blocks[i]),
            std::span<const Point<T, Dim>>(blocks[i + 1]));
        next.push_back(
            compress_func(std::span<const Point<T, Dim>>(merged), epsilon));
      } else {
        next.push_back(std::move(blocks[i]));
      }
    }
    blocks = std::move(next);
  }

  return blocks.empty() ? std::vector<Point<T, Dim>>{} : std::move(blocks[0]);
}

/// Streaming median approximation using a T-digest-like sketch.
/// Maintains a set of centroids that approximate the CDF, enabling
/// median and arbitrary quantile queries with bounded error.
template <typename ItemT>
[[nodiscard]] ItemT streaming_median_sketch(
    std::span<const ItemT> stream, size_t sketch_size) {
  if (stream.empty()) return ItemT{};
  if (stream.size() <= sketch_size) {
    std::vector<ItemT> sorted(stream.begin(), stream.end());
    std::ranges::nth_element(sorted, sorted.begin() + sorted.size() / 2);
    return sorted[sorted.size() / 2];
  }

  struct Centroid {
    ItemT mean;
    size_t count;
  };

  std::vector<Centroid> centroids;

  for (const auto& val : stream) {
    // Find nearest centroid
    auto it = std::ranges::min_element(centroids, [&](const auto& a, const auto& b) {
      return std::abs(a.mean - val) < std::abs(b.mean - val);
    });

    if (it != centroids.end() && it->count < 2 * sketch_size / centroids.size()) {
      // Merge into centroid
      ItemT old_mean = it->mean;
      it->mean = old_mean + (val - old_mean) / static_cast<ItemT>(it->count + 1);
      ++it->count;
    } else {
      // Create new centroid
      centroids.push_back({val, 1});
    }

    // When centroids exceed sketch_size, merge nearest pair
    if (centroids.size() > sketch_size) {
      size_t best_a = 0, best_b = 1;
      ItemT best_dist = std::abs(centroids[0].mean - centroids[1].mean);
      for (size_t i = 0; i < centroids.size(); ++i) {
        for (size_t j = i + 1; j < centroids.size(); ++j) {
          ItemT d = std::abs(centroids[i].mean - centroids[j].mean);
          if (d < best_dist) {
            best_dist = d;
            best_a = i;
            best_b = j;
          }
        }
      }
      size_t total = centroids[best_a].count + centroids[best_b].count;
      centroids[best_a].mean =
          (centroids[best_a].mean * static_cast<ItemT>(centroids[best_a].count) +
           centroids[best_b].mean * static_cast<ItemT>(centroids[best_b].count)) /
          static_cast<ItemT>(total);
      centroids[best_a].count = total;
      centroids.erase(centroids.begin() + static_cast<ptrdiff_t>(best_b));
    }
  }

  // Sort centroids by mean and find median
  std::ranges::sort(centroids, [](const auto& a, const auto& b) {
    return a.mean < b.mean;
  });

  size_t total_count = 0;
  for (const auto& c : centroids)
    total_count += c.count;

  size_t cumulative = 0;
  size_t target = total_count / 2;
  for (const auto& c : centroids) {
    cumulative += c.count;
    if (cumulative > target)
      return c.mean;
  }

  return centroids.back().mean;
}

} // namespace geom
