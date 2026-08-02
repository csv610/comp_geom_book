#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <limits>
#include <optional>
#include <ranges>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] Polygon<T> visibility_polygon(
    const Point<T, 2>& observer,
    const Polygon<T>& polygon) {
  if (polygon.size() < 3) return Polygon<T>{};

  size_t n = polygon.size();
  auto angle = [&](size_t i) -> T {
    auto d = polygon[i] - observer;
    return std::atan2(static_cast<double>(d.y()), static_cast<double>(d.x()));
  };

  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), size_t{0});
  std::ranges::sort(order, [&](size_t a, size_t b) {
    return angle(a) < angle(b);
  });

  auto is_intersecting = [&](const Point<T, 2>& a, const Point<T, 2>& b) -> bool {
    Segment<T, 2> ray(observer, b);
    for (size_t i = 0; i < n; ++i) {
      if (polygon.edge(i).a() == observer || polygon.edge(i).b() == observer)
        continue;
      if (ray.intersect(polygon.edge(i)))
        return true;
    }
    return false;
  };

  std::vector<Point<T, 2>> visible;
  for (size_t i = 0; i < n; ++i) {
    const auto& v = polygon[order[i]];
    if (!is_intersecting(observer, v))
      visible.push_back(v);
  }

  if (visible.size() < 3)
    return Polygon<T>{};

  return Polygon<T>{std::move(visible)};
}

template <scalar T>
[[nodiscard]] bool is_visible(
    const Point<T, 2>& a,
    const Point<T, 2>& b,
    const Polygon<T>& polygon) {
  if (!polygon.contains(a) || !polygon.contains(b))
    return false;

  Segment<T, 2> seg(a, b);

  for (size_t i = 0; i < polygon.size(); ++i) {
    const auto& vi = polygon[i];
    const auto& vj = polygon[(i + 1) % polygon.size()];

    if (vi == a || vi == b || vj == a || vj == b)
      continue;

    if (seg.intersect(polygon.edge(i)))
      return false;
  }

  Point<T, 2> mid = seg.midpoint();
  return polygon.contains(mid);
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> art_gallery_guard_positions(
    const Polygon<T>& polygon) {
  std::vector<Point<T, 2>> guards;
  if (polygon.size() < 3) return guards;

  auto tri = polygon;

  std::vector<Point<T, 2>> remaining(tri.vertices());
  while (remaining.size() > 3) {
    bool found = false;
    for (size_t i = 0; i < remaining.size(); ++i) {
      size_t prev = (i == 0) ? remaining.size() - 1 : i - 1;
      size_t next = (i + 1) % remaining.size();

      if (is_visible(remaining[prev], remaining[next],
                     Polygon<T>(remaining))) {
        guards.push_back(remaining[i]);
        remaining.erase(remaining.begin() + static_cast<ptrdiff_t>(i));
        found = true;
        break;
      }
    }
    if (!found) break;
  }

  if (!remaining.empty())
    guards.push_back(remaining[0]);

  return guards;
}

template <scalar T>
[[nodiscard]] Polygon<T> weak_visibility_polygon(
    const Segment<T, 2>& edge,
    const Polygon<T>& polygon) {
  if (polygon.size() < 3) return Polygon<T>{};

  std::vector<Point<T, 2>> visible;
  for (size_t i = 0; i < polygon.size(); ++i) {
    const auto& v = polygon[i];
    if (v == edge.a() || v == edge.b()) continue;
    for (T t = T{0}; t <= T{1}; t += T{0.1}) {
      auto p = edge.point_at(t);
      if (is_visible(p, v, polygon)) {
        visible.push_back(v);
        break;
      }
    }
  }

  if (visible.size() < 3) return Polygon<T>{};
  return Polygon<T>{std::move(visible)};
}

} // namespace geom
