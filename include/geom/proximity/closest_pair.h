#pragma once

#include <geom/core/point.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

namespace detail {

template <scalar T>
[[nodiscard]] std::pair<Point<T, 2>, Point<T, 2>> closest_pair_bruteforce_impl(
    std::span<const Point<T, 2>> pts) {
  T min_d = std::numeric_limits<T>::max();
  std::pair<Point<T, 2>, Point<T, 2>> result{pts[0], pts[1]};
  for (size_t i = 0; i < pts.size(); ++i) {
    for (size_t j = i + 1; j < pts.size(); ++j) {
      T d = pts[i].squared_distance(pts[j]);
      if (d < min_d) {
        min_d = d;
        result = {pts[i], pts[j]};
      }
    }
  }
  return result;
}

template <scalar T>
[[nodiscard]] std::pair<Point<T, 2>, Point<T, 2>> closest_pair_rec(
    std::span<const Point<T, 2>> px_sorted) {
  if (px_sorted.size() <= 3)
    return closest_pair_bruteforce_impl(px_sorted);

  size_t mid = px_sorted.size() / 2;
  auto px_left = px_sorted.first(mid);
  auto px_right = px_sorted.subspan(mid);
  T mid_x = px_sorted[mid].x();

  auto [p1l, p2l] = closest_pair_rec(px_left);
  auto [p1r, p2r] = closest_pair_rec(px_right);

  T dl = p1l.squared_distance(p2l);
  T dr = p1r.squared_distance(p2r);
  T d = std::min(dl, dr);
  auto best = dl < dr ? std::pair{p1l, p2l} : std::pair{p1r, p2r};

  std::vector<const Point<T, 2>*> strip_ptrs;
  strip_ptrs.reserve(px_sorted.size());
  for (const auto& p : px_sorted)
    if (std::abs(p.x() - mid_x) < d)
      strip_ptrs.push_back(&p);

  std::ranges::sort(strip_ptrs, [](const auto* a, const auto* b) {
    return a->y() < b->y();
  });

  for (size_t i = 0; i < strip_ptrs.size(); ++i) {
    for (size_t j = i + 1; j < strip_ptrs.size() && j < i + 8; ++j) {
      T d_strip = strip_ptrs[i]->squared_distance(*strip_ptrs[j]);
      if (d_strip < d) {
        d = d_strip;
        best = {*strip_ptrs[i], *strip_ptrs[j]};
      }
    }
  }

  return best;
}

} // namespace detail

template <scalar T>
[[nodiscard]] std::pair<Point<T, 2>, Point<T, 2>> closest_pair_bruteforce(
    std::span<const Point<T, 2>> points) {
  return detail::closest_pair_bruteforce_impl(points);
}

template <scalar T>
[[nodiscard]] std::pair<Point<T, 2>, Point<T, 2>> closest_pair(
    std::span<const Point<T, 2>> points) {
  std::vector<Point<T, 2>> px(points.begin(), points.end());
  std::ranges::sort(px, [](const auto& a, const auto& b) { return a.x() < b.x(); });
  return detail::closest_pair_rec<T>(px);
}

} // namespace geom
