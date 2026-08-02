#pragma once

#include <geom/core/concepts.h>
#include <geom/core/bbox.h>
#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <cstddef>
#include <deque>
#include <limits>
#include <map>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace geom {

// ============================================================
//  Interval helper type
// ============================================================

template <scalar T>
struct Interval {
  T min;
  T max;

  constexpr Interval() noexcept : min(T{0}), max(T{0}) {}
  constexpr Interval(T min, T max) noexcept : min(min), max(max) {}

  [[nodiscard]] constexpr T length() const noexcept { return max - min; }
  [[nodiscard]] constexpr bool contains(T val) const noexcept {
    return val >= min && val <= max;
  }
  [[nodiscard]] constexpr bool overlaps(const Interval& other) const noexcept {
    return max >= other.min && min <= other.max;
  }

  constexpr auto operator<=>(const Interval&) const = default;
};

// ============================================================
// 42.6  1D Interval Intersection
// ============================================================

template <scalar T>
[[nodiscard]] constexpr std::optional<Interval<T>>
interval_intersection(const Interval<T>& a,
                      const Interval<T>& b) noexcept {
  T lo = std::max(a.min, b.min);
  T hi = std::min(a.max, b.max);
  if (lo > hi) return std::nullopt;
  return Interval<T>{lo, hi};
}

// ============================================================
// 42.3  Convex Polygon Intersection (Sutherland–Hodgman)
// ============================================================

namespace detail {

template <scalar T>
[[nodiscard]] Point<T, 2> clip_edge_intersect(const Point<T, 2>& a,
                                                const Point<T, 2>& b,
                                                const Point<T, 2>& cp,
                                                const Point<T, 2>& cq) noexcept {
  auto d = cq - cp;
  T t = cross(d, a - cp) / cross(d, a - b);
  return a + (b - a) * t;
}

template <scalar T>
[[nodiscard]] bool clip_inside(const Point<T, 2>& pt,
                                const Point<T, 2>& cp,
                                const Point<T, 2>& cq) noexcept {
  return cross(cq - cp, pt - cp) >= 0;
}

template <scalar T>
[[nodiscard]] Polygon<T>
clip_polygon_by_edge(const Polygon<T>& subject,
                     const Point<T, 2>& cp,
                     const Point<T, 2>& cq) noexcept {
  if (subject.size() < 3) return Polygon<T>{};
  std::vector<Point<T, 2>> output;
  size_t n = subject.size();

  for (size_t i = 0; i < n; ++i) {
    auto curr = subject[i];
    auto next = subject[(i + 1) % n];
    bool curr_in = clip_inside(curr, cp, cq);
    bool next_in = clip_inside(next, cp, cq);

    if (curr_in && next_in) {
      output.push_back(next);
    } else if (curr_in && !next_in) {
      output.push_back(clip_edge_intersect(curr, next, cp, cq));
    } else if (!curr_in && next_in) {
      output.push_back(clip_edge_intersect(curr, next, cp, cq));
      output.push_back(next);
    }
  }
  return Polygon<T>{std::move(output)};
}

} // namespace detail

template <scalar T>
[[nodiscard]] Polygon<T>
polygon_intersection(const Polygon<T>& a,
                     const Polygon<T>& b) noexcept {
  auto clip = a;
  auto clip_poly = b;
  clip_poly.ensure_ccw();

  size_t m = clip_poly.size();
  for (size_t i = 0; i < m && clip.size() >= 3; ++i) {
    auto cp = clip_poly[i];
    auto cq = clip_poly[(i + 1) % m];
    clip = detail::clip_polygon_by_edge(clip, cp, cq);
  }
  return clip;
}

// ============================================================
// 42.4  Convex Polygon Union
// ============================================================

namespace detail {

template <scalar T>
[[nodiscard]] bool
poly_contains_poly(const Polygon<T>& outer,
                   const Polygon<T>& inner) noexcept {
  for (const auto& v : inner.vertices())
    if (!outer.contains(v)) return false;
  return true;
}

template <scalar T>
[[nodiscard]] bool
polygons_disjoint(const Polygon<T>& a, const Polygon<T>& b) noexcept {
  for (const auto& v : a.vertices())
    if (b.contains(v)) return false;
  for (const auto& v : b.vertices())
    if (a.contains(v)) return false;
  return polygon_intersection(a, b).size() < 3;
}

} // namespace detail

template <scalar T>
[[nodiscard]] std::vector<Polygon<T>>
polygon_union(const Polygon<T>& a, const Polygon<T>& b) noexcept {
  if (detail::poly_contains_poly(a, b)) return {a};
  if (detail::poly_contains_poly(b, a)) return {b};
  if (detail::polygons_disjoint(a, b)) return {a, b};

  auto inter = polygon_intersection(a, b);
  if (inter.size() < 3) return {a, b};

  std::vector<Point<T, 2>> all;
  for (const auto& v : a.vertices())
    if (!b.contains(v)) all.push_back(v);
  for (const auto& v : b.vertices())
    if (!a.contains(v)) all.push_back(v);
  for (const auto& v : inter.vertices())
    all.push_back(v);

  if (all.size() < 3) return {};

  auto centroid = std::accumulate(all.begin(), all.end(), Point<T, 2>{})
                  / static_cast<T>(all.size());

  std::ranges::sort(all, [&](const auto& p, const auto& q) noexcept {
    auto ap = p - centroid;
    auto aq = q - centroid;
    T ang_p = std::atan2(static_cast<double>(ap.y()),
                         static_cast<double>(ap.x()));
    T ang_q = std::atan2(static_cast<double>(aq.y()),
                         static_cast<double>(aq.x()));
    return ang_p < ang_q;
  });

  Polygon<T> result{std::move(all)};
  if (result.is_convex()) return {result};

  return {a, b};
}

// ============================================================
// 42.5  Boolean Operations on Simple Polygons
// ============================================================

template <scalar T>
[[nodiscard]] std::vector<Polygon<T>>
segment_set_intersection(const Polygon<T>& a,
                         const Polygon<T>& b) noexcept {
  auto inter = polygon_intersection(a, b);
  if (inter.size() >= 3) return {std::move(inter)};
  return {};
}

// ============================================================
// 42.1  Sweep-Line Intersection (Bentley–Ottmann)
// ============================================================

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>>
sweep_line_intersect(std::span<const Segment<T, 2>> segments) noexcept {
  enum class EventType { LEFT, RIGHT, INTERSECTION };
  struct Event {
    T x;
    T y;
    EventType type;
    size_t s1;
    size_t s2;
  };

  struct SegComp {
    T sweep_x;
    std::span<const Segment<T, 2>> segs;

    bool operator()(size_t i, size_t j) const noexcept {
      auto y_at = [&](size_t idx) noexcept -> T {
        auto& s = segs[idx];
        T dx = s.b().x() - s.a().x();
        if (approx_zero(dx)) return s.a().y();
        T t = (sweep_x - s.a().x()) / dx;
        t = std::clamp(t, T{0}, T{1});
        return s.a().y() + (s.b().y() - s.a().y()) * t;
      };
      T yi = y_at(i);
      T yj = y_at(j);
      if (approx_equal(yi, yj)) return i < j;
      return yi < yj;
    }
  };

  std::vector<Event> events;
  for (size_t i = 0; i < segments.size(); ++i) {
    auto& s = segments[i];
    if (s.a().x() < s.b().x() ||
        (approx_equal(s.a().x(), s.b().x()) && s.a().y() <= s.b().y())) {
      events.push_back({s.a().x(), s.a().y(), EventType::LEFT, i, i});
      events.push_back({s.b().x(), s.b().y(), EventType::RIGHT, i, i});
    } else {
      events.push_back({s.b().x(), s.b().y(), EventType::LEFT, i, i});
      events.push_back({s.a().x(), s.a().y(), EventType::RIGHT, i, i});
    }
  }

  std::ranges::sort(events, [](const Event& e, const Event& f) noexcept {
    if (!approx_equal(e.x, f.x)) return e.x < f.x;
    if (!approx_equal(e.y, f.y)) return e.y < f.y;
    return static_cast<int>(e.type) < static_cast<int>(f.type);
  });

  SegComp comp{events[0].x, segments};
  std::set<size_t, SegComp> active(comp);
  std::vector<std::pair<size_t, size_t>> results;

  for (size_t ei = 0; ei < events.size(); ++ei) {
    auto& ev = events[ei];
    comp.sweep_x = ev.x;

    if (ev.type == EventType::LEFT) {
      active.insert(ev.s1);
      auto it = active.find(ev.s1);
      if (it != active.begin()) {
        auto prev = std::prev(it);
        auto xp = segments[*prev].intersect(segments[*it]);
        if (xp) results.emplace_back(*prev, *it);
      }
      auto next = std::next(it);
      if (next != active.end()) {
        auto xp = segments[*it].intersect(segments[*next]);
        if (xp) results.emplace_back(*it, *next);
      }
    } else if (ev.type == EventType::RIGHT) {
      auto it = active.find(ev.s1);
      if (it == active.end()) continue;
      auto prev = (it != active.begin())
                      ? std::optional(std::prev(it))
                      : std::optional<decltype(it)>();
      auto next = std::next(it);
      active.erase(it);
      if (prev && next != active.end()) {
        auto xp = segments[**prev].intersect(segments[*next]);
        if (xp) results.emplace_back(**prev, *next);
      }
    }
  }

  auto dedup_end = std::unique(results.begin(), results.end(),
    [](const auto& a, const auto& b) noexcept {
      return (a.first == b.first && a.second == b.second) ||
             (a.first == b.second && a.second == b.first);
    });
  results.erase(dedup_end, results.end());

  return results;
}

// ============================================================
// 42.7  Box Intersection (Sweep and Prune)
// ============================================================

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>>
box_intersection(std::span<const BBox<T, 2>> boxes) noexcept {
  struct Endpoint {
    T pos;
    size_t id;
    bool is_min;
  };

  std::vector<Endpoint> ends;
  ends.reserve(boxes.size() * 2);
  for (size_t i = 0; i < boxes.size(); ++i) {
    ends.push_back({boxes[i].min().x(), i, true});
    ends.push_back({boxes[i].max().x(), i, false});
  }

  std::ranges::sort(ends, [](const Endpoint& a, const Endpoint& b) noexcept {
    if (!approx_equal(a.pos, b.pos)) return a.pos < b.pos;
    if (a.is_min != b.is_min) return a.is_min > b.is_min;
    return a.id < b.id;
  });

  std::vector<std::pair<size_t, size_t>> results;
  std::vector<size_t> active;

  for (auto& ep : ends) {
    if (ep.is_min) {
      for (auto other : active) {
        if (boxes[ep.id].min().y() <= boxes[other].max().y() &&
            boxes[ep.id].max().y() >= boxes[other].min().y()) {
          if (ep.id < other)
            results.emplace_back(ep.id, other);
          else
            results.emplace_back(other, ep.id);
        }
      }
      active.push_back(ep.id);
    } else {
      auto it = std::ranges::find(active, ep.id);
      if (it != active.end()) active.erase(it);
    }
  }

  auto dedup_end = std::unique(results.begin(), results.end());
  results.erase(dedup_end, results.end());
  return results;
}

} // namespace geom
