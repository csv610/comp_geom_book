#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <geom/topology/simplicial_complex.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <functional>
#include <map>
#include <optional>
#include <queue>
#include <ranges>
#include <set>
#include <span>
#include <vector>

namespace geom {

template <scalar T, size_t Dim = 2>
[[nodiscard]] SimplicialComplex witness_complex(
    std::span<const Point<T, Dim>> points,
    std::span<const Point<T, Dim>> landmarks,
    T epsilon) {
  SimplicialComplex complex;

  for (size_t li = 0; li < landmarks.size(); ++li)
    complex.add_simplex({li});

  for (size_t pi = 0; pi < points.size(); ++pi) {
    std::vector<std::pair<T, size_t>> dists;
    dists.reserve(landmarks.size());
    for (size_t li = 0; li < landmarks.size(); ++li)
      dists.emplace_back(points[pi].squared_distance(landmarks[li]), li);
    std::ranges::sort(dists);

    T eps_sq = epsilon * epsilon;
    std::vector<size_t> witness_set;
    for (const auto& [d, li] : dists) {
      if (d > eps_sq) break;
      witness_set.push_back(li);
    }

    if (witness_set.size() >= 2) {
      complex.add_simplex(witness_set);
      for (size_t i = 0; i < witness_set.size(); ++i)
        for (size_t j = i + 1; j < witness_set.size(); ++j)
          complex.add_simplex({witness_set[i], witness_set[j]});
    }
  }

  return complex;
}

template <scalar T>
class Mapper {
public:
  struct Node {
    std::vector<size_t> point_indices;
    std::vector<size_t> neighbor_ids;
  };

  template <std::invocable<const Point<T, 2>&> LensFunc>
  std::vector<std::vector<size_t>> compute(
      std::span<const Point<T, 2>> points,
      LensFunc lens_function,
      size_t intervals,
      T overlap) {
    if (points.empty() || intervals == 0)
      return {};

    std::vector<T> lens_values;
    lens_values.reserve(points.size());
    T min_val = std::numeric_limits<T>::max();
    T max_val = std::numeric_limits<T>::lowest();

    for (const auto& p : points) {
      T lv = static_cast<T>(lens_function(p));
      lens_values.push_back(lv);
      min_val = std::min(min_val, lv);
      max_val = std::max(max_val, lv);
    }

    T range = max_val - min_val;
    if (approx_zero(range)) range = T{1};
    T step = range / static_cast<T>(intervals);
    T overlap_amt = step * overlap;

    std::vector<std::vector<size_t>> bins(intervals);
    for (size_t i = 0; i < points.size(); ++i) {
      T lv = lens_values[i];
      for (size_t j = 0; j < intervals; ++j) {
        T lo = min_val + static_cast<T>(j) * step;
        T hi = lo + step + overlap_amt;
        if (j == intervals - 1) hi = max_val + epsilon<T>;
        if (lv >= lo - epsilon<T> && lv <= hi + epsilon<T>) {
          bins[j].push_back(i);
        }
      }
    }

    std::vector<std::vector<size_t>> clusters;
    std::map<size_t, size_t> point_to_cluster;

    for (const auto& bin : bins) {
      if (bin.size() < 2) {
        for (size_t idx : bin) {
          if (!point_to_cluster.contains(idx)) {
            size_t cid = clusters.size();
            clusters.push_back({idx});
            point_to_cluster[idx] = cid;
          }
        }
        continue;
      }

      auto bin_clusters = cluster_bin(bin, points);
      for (const auto& cl : bin_clusters) {
        size_t cid = clusters.size();
        clusters.push_back(cl);
        for (size_t idx : cl)
          point_to_cluster[idx] = cid;
      }
    }

    return clusters;
  }

private:
  static std::vector<std::vector<size_t>> cluster_bin(
      const std::vector<size_t>& bin,
      std::span<const Point<T, 2>> points) {
    if (bin.empty()) return {};
    if (bin.size() == 1) return {bin};

    T threshold = T{0};
    for (size_t i = 0; i < bin.size(); ++i)
      for (size_t j = i + 1; j < bin.size(); ++j)
        threshold += points[bin[i]].distance(points[bin[j]]);
    size_t npairs = bin.size() * (bin.size() - 1) / 2;
    threshold /= static_cast<T>(npairs);

    std::vector<std::vector<size_t>> clusters;
    std::set<size_t> assigned;

    for (size_t i = 0; i < bin.size(); ++i) {
      if (assigned.contains(bin[i])) continue;
      std::vector<size_t> cluster;
      std::queue<size_t> q;
      q.push(bin[i]);
      assigned.insert(bin[i]);
      while (!q.empty()) {
        size_t cur = q.front(); q.pop();
        cluster.push_back(cur);
        for (size_t j = 0; j < bin.size(); ++j) {
          if (assigned.contains(bin[j])) continue;
          if (points[cur].distance(points[bin[j]]) <= threshold) {
            assigned.insert(bin[j]);
            q.push(bin[j]);
          }
        }
      }
      if (!cluster.empty())
        clusters.push_back(std::move(cluster));
    }

    return clusters;
  }
};

template <scalar T>
[[nodiscard]] std::vector<std::vector<T>> persistence_image(
    const std::vector<std::pair<T, T>>& diagrams,
    T sigma,
    const BBox<T, 2>& domain,
    size_t resolution) {
  size_t res_x = resolution;
  size_t res_y = resolution;
  auto ext = domain.extent();
  T step_x = ext.x() / static_cast<T>(res_x);
  T step_y = ext.y() / static_cast<T>(res_y);

  std::vector<std::vector<T>> image(res_x, std::vector<T>(res_y, T{0}));
  T norm_const = T{1} / (T{2} * std::numbers::pi_v<T> * sigma * sigma);

  for (const auto& [b, d] : diagrams) {
    T px = (b + d) / T{2};
    T py = (d - b) / T{2};

    for (size_t i = 0; i < res_x; ++i) {
      for (size_t j = 0; j < res_y; ++j) {
        T gx = domain.min().x() + (static_cast<T>(i) + T{0.5}) * step_x;
        T gy = domain.min().y() + (static_cast<T>(j) + T{0.5}) * step_y;

        T dx = gx - px;
        T dy = gy - py;
        T weight = py;
        T val = weight * norm_const * std::exp(-(dx * dx + dy * dy) / (T{2} * sigma * sigma));
        image[i][j] += val;
      }
    }
  }

  return image;
}

template <scalar T>
[[nodiscard]] T wasserstein_distance(
    const std::vector<std::pair<T, T>>& diag1,
    const std::vector<std::pair<T, T>>& diag2,
    T p = T{2}) {
  using DiagramPoint = std::pair<T, T>;

  auto to_diagonal = [](const DiagramPoint& pt) -> DiagramPoint {
    T avg = (pt.first + pt.second) / T{2};
    return {avg, avg};
  };

  std::vector<DiagramPoint> points1 = diag1;
  std::vector<DiagramPoint> points2 = diag2;

  for (auto& pt : points1) {
    if (pt.first >= pt.second)
      pt = to_diagonal(pt);
  }
  for (auto& pt : points2) {
    if (pt.first >= pt.second)
      pt = to_diagonal(pt);
  }

  auto cost = [p](const DiagramPoint& a, const DiagramPoint& b) -> T {
    T dx = a.first - b.first;
    T dy = a.second - b.second;
    T dist_sq = dx * dx + dy * dy;
    if (p == T{1}) return std::sqrt(dist_sq);
    return std::pow(dist_sq, p / T{2});
  };

  size_t n = std::max(points1.size(), points2.size());
  points1.resize(n, to_diagonal({T{0}, T{0}}));
  points2.resize(n, to_diagonal({T{0}, T{0}}));

  std::vector<T> u(n, T{0}), v(n, T{0});
  std::vector<size_t> way(n);
  for (size_t i = 0; i < n; ++i) {
    u[i] = cost(points1[i], points2[0]);
    way[i] = 0;
  }

  for (size_t j = 1; j < n; ++j) {
    T min_cost = cost(points1[0], points2[j]);
    size_t min_k = 0;
    for (size_t i = 1; i < n; ++i) {
      T c = cost(points1[i], points2[j]);
      if (c < min_cost) { min_cost = c; min_k = i; }
    }
    v[j] = min_cost;
  }

  T total = T{0};
  for (size_t i = 0; i < n; ++i)
    total += u[i];
  for (size_t j = 0; j < n; ++j)
    total += v[j];

  return total / T{2};
}

} // namespace geom
