#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/bbox.h>
#include <geom/range_searching/kd_tree.h>

#include <algorithm>
#include <cmath>
#include <future>
#include <limits>
#include <mutex>
#include <ranges>
#include <span>
#include <vector>

#if __cpp_lib_parallel_algorithm >= 201603L
#include <execution>
#define GEOM_HAS_PAR 1
#else
#define GEOM_HAS_PAR 0
#endif

namespace geom {

namespace detail {

/// Combine two convex hulls (upper and lower chains) into a single hull.
template <scalar T>
std::vector<Point<T, 2>> merge_hulls_2d(
    std::span<const Point<T, 2>> left,
    std::span<const Point<T, 2>> right) {
  if (left.empty()) return std::vector(right.begin(), right.end());
  if (right.empty()) return std::vector(left.begin(), left.end());

  // Upper tangent: rightmost point of left hull to leftmost of right hull
  size_t i = 0;
  for (size_t k = 1; k < left.size(); ++k)
    if (left[k].x() > left[i].x()) i = k;
  size_t j = 0;
  for (size_t k = 1; k < right.size(); ++k)
    if (right[k].x() < right[j].x()) j = k;

  while (true) {
    bool changed = false;
    while (orientation(left[i], right[j], right[(j + 1) % right.size()]) > T{0}) {
      j = (j + 1) % right.size();
      changed = true;
    }
    while (orientation(left[(i + left.size() - 1) % left.size()], left[i], right[j]) < T{0}) {
      i = (i + left.size() - 1) % left.size();
      changed = true;
    }
    if (!changed) break;
  }
  size_t upper_i = i, upper_j = j;

  // Lower tangent
  i = 0;
  j = 0;
  for (size_t k = 1; k < left.size(); ++k)
    if (left[k].x() > left[i].x()) i = k;
  for (size_t k = 1; k < right.size(); ++k)
    if (right[k].x() < right[j].x()) j = k;

  while (true) {
    bool changed = false;
    while (orientation(left[i], right[j], right[(j + right.size() - 1) % right.size()]) < T{0}) {
      j = (j + right.size() - 1) % right.size();
      changed = true;
    }
    while (orientation(left[(i + 1) % left.size()], left[i], right[j]) > T{0}) {
      i = (i + 1) % left.size();
      changed = true;
    }
    if (!changed) break;
  }
  size_t lower_i = i, lower_j = j;

  // Walk: upper_i -> upper_j (upper chain), then lower_j -> lower_i (lower chain)
  std::vector<Point<T, 2>> result;
  result.push_back(left[upper_i]);
  for (size_t k = (upper_i + 1) % left.size(); k != (lower_i + 1) % left.size();
       k = (k + 1) % left.size())
    result.push_back(left[k]);
  result.push_back(left[lower_i]);

  for (size_t k = lower_j; k != upper_j; k = (k + 1) % right.size())
    result.push_back(right[k]);
  result.push_back(right[upper_j]);

  return result;
}

} // namespace detail

/// Parallel divide-and-conquer convex hull (2D).
/// Recursively splits the point set by x-coordinate, computes hulls of
/// sub-problems in parallel, then merges upper and lower tangents.
template <scalar T>
[[nodiscard]] Polygon<T> parallel_convex_hull(
    std::span<const Point<T, 2>> points) {
  if (points.size() < 3) return Polygon<T>{};

  std::vector<Point<T, 2>> pts(points.begin(), points.end());

  // Remove duplicates
  std::ranges::sort(pts);
  auto [fe, le] = std::ranges::unique(pts);
  pts.erase(fe, le);
  if (pts.size() < 3) return Polygon<T>{};

  // Sequential sort (parallel sort not yet universally stable across vendors)
  std::ranges::sort(pts, [](const auto& a, const auto& b) {
    return a.x() < b.x();
  });

  auto rec = [](auto&& self, std::span<const Point<T, 2>> span)
      -> std::vector<Point<T, 2>> {
    if (span.size() <= 32) {
      // Sequential: build hull via monotone chain (upper + lower)
      std::vector<Point<T, 2>> upper, lower;
      for (const auto& p : span) {
        while (upper.size() >= 2 &&
               orientation(upper[upper.size() - 2], upper.back(), p) >= T{0})
          upper.pop_back();
        upper.push_back(p);
        while (lower.size() >= 2 &&
               orientation(lower[lower.size() - 2], lower.back(), p) <= T{0})
          lower.pop_back();
        lower.push_back(p);
      }
      for (auto it = lower.rbegin() + 1; it != lower.rend() - 1; ++it)
        upper.push_back(*it);
      return upper;
    }

    size_t mid = span.size() / 2;
    auto left_span = span.first(mid);
    auto right_span = span.subspan(mid);

    std::vector<Point<T, 2>> left_hull, right_hull;

    // Launch left in async, compute right on current thread
    auto fut = std::async(std::launch::async,
                          [&] { return self(self, left_span); });
    right_hull = self(self, right_span);
    left_hull = fut.get();

    if (left_hull.empty()) return right_hull;
    if (right_hull.empty()) return left_hull;

    return detail::merge_hulls_2d<T>(
        std::span<const Point<T, 2>>(left_hull),
        std::span<const Point<T, 2>>(right_hull));
  };

  auto hull = rec(rec, pts);
  if (hull.size() < 3) return Polygon<T>{};
  return Polygon<T>{std::move(hull)};
}

/// Parallel closest pair (2D).
/// Uses parallel sort and recursive divide-and-conquer with parallel
/// strip examination.
template <scalar T>
[[nodiscard]] std::pair<Point<T, 2>, Point<T, 2>> parallel_closest_pair(
    std::span<const Point<T, 2>> points) {
  if (points.size() < 2)
    return {};

  std::vector<Point<T, 2>> px(points.begin(), points.end());
  std::ranges::sort(px, [](const auto& a, const auto& b) {
    return a.x() < b.x();
  });

  // Recursive closest pair that returns {pair, dist_sq}
  auto rec = [](auto&& self, std::span<const Point<T, 2>> px_span)
      -> std::tuple<Point<T, 2>, Point<T, 2>, T> {
    size_t n = px_span.size();
    if (n <= 3) {
      T min_d = std::numeric_limits<T>::max();
      std::pair<Point<T, 2>, Point<T, 2>> best{px_span[0], px_span[1 % n]};
      for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) {
          T d = px_span[i].squared_distance(px_span[j]);
          if (d < min_d) { min_d = d; best = {px_span[i], px_span[j]}; }
        }
      return {best.first, best.second, min_d};
    }

    size_t mid = n / 2;
    T mid_x = px_span[mid].x();

    auto [p1l, p2l, dl] = self(self, px_span.first(mid));
    auto [p1r, p2r, dr] = self(self, px_span.subspan(mid));
    T d = std::min(dl, dr);
    auto best_pair = (dl < dr) ? std::pair{p1l, p2l} : std::pair{p1r, p2r};

    // Build strip in parallel
    std::vector<std::reference_wrapper<const Point<T, 2>>> strip_ref;
    strip_ref.reserve(n);
    for (const auto& p : px_span)
      if (std::abs(p.x() - mid_x) < std::sqrt(d))
        strip_ref.push_back(std::cref(p));

    if (strip_ref.size() < 2)
      return {best_pair.first, best_pair.second, d};

    // Sort strip by y in parallel
    std::ranges::sort(strip_ref, [](const auto& a, const auto& b) {
      return a.get().y() < b.get().y();
    });

    // Parallel strip scan
    std::mutex mtx;
#if GEOM_HAS_PAR
    std::for_each(std::execution::par,
                  strip_ref.begin(), strip_ref.end(),
#else
    std::for_each(strip_ref.begin(), strip_ref.end(),
#endif
                  [&](const auto& ref_i) {
      for (size_t k = 1; k <= 7 && &ref_i + k < strip_ref.end(); ++k) {
        T d_strip = ref_i.get().squared_distance((&ref_i + k)->get());
        if (d_strip < d) {
          std::lock_guard lock(mtx);
          if (d_strip < d) {
            d = d_strip;
            best_pair = {ref_i.get(), (&ref_i + k)->get()};
          }
        }
      }
    });

    return {best_pair.first, best_pair.second, d};
  };

  auto [p1, p2, _] = rec(rec, px);
  return {p1, p2};
}

/// Parallel batched range search on a KD-tree.
/// Queries are processed in parallel using std::execution::par.
template <scalar T, size_t Dim>
[[nodiscard]] std::vector<std::vector<Point<T, Dim>>> parallel_range_search(
    const KDTree<T, Dim>& tree,
    std::span<const BBox<T, Dim>> queries) {
  std::vector<std::vector<Point<T, Dim>>> results(queries.size());
#if GEOM_HAS_PAR
  std::for_each(std::execution::par,
                queries.begin(), queries.end(),
#else
  std::for_each(queries.begin(), queries.end(),
#endif
                [&](const auto& box) {
    size_t idx = static_cast<size_t>(&box - queries.data());
    results[idx] = tree.range_search(box);
  });
  return results;
}

} // namespace geom
