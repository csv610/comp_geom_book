#pragma once

#include <geom/arrangements/arrangement.h>
#include <geom/core/concepts.h>
#include <geom/core/line.h>
#include <geom/core/plane.h>
#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace geom {

// --------------------------------------------------
//  Helper: ray–segment intersection in 2D
// --------------------------------------------------

template <scalar T>
[[nodiscard]] std::optional<Point<T, 2>>
ray_segment_intersect_2d(const Point<T, 2>& origin,
                         const Vector<T, 2>& dir,
                         const Segment<T, 2>& seg) noexcept {
  auto d = seg.direction();
  T denom = cross(dir, d);
  if (approx_zero(denom)) return std::nullopt;
  auto diff = seg.a() - origin;
  T t = cross(diff, d) / denom;
  T u = cross(diff, dir) / denom;
  if (t >= 0 && u >= 0 && u <= T{1})
    return Point<T, 2>{origin + dir * t};
  return std::nullopt;
}

// ============================================================
// 41.1  Ray–Polygon Intersection (Möller–Trumbore style)
// ============================================================

template <scalar T>
[[nodiscard]] std::optional<T>
ray_intersect_polygon(const Point<T, 3>& origin,
                      const Vector<T, 3>& dir,
                      const Polygon<T>& poly,
                      const Plane<T>& plane) noexcept {
  auto hit = plane.intersect(Line<T, 3>(origin, origin + dir));
  if (!hit) return std::nullopt;

  T dist = Vector<T, 3>(origin, *hit).dot(dir.normalized());
  if (dist < 0) return std::nullopt;

  Point<T, 2> hp{hit->x(), hit->y()};
  if (!poly.contains(hp)) return std::nullopt;
  return dist;
}

// ============================================================
// 41.2  Ray-Shooting KD-Tree over Planar Segments (2D)
// ============================================================

template <scalar T>
class RayShootingKD {
  struct Node {
    BBox<T, 2> box;
    int split_axis = -1;
    T split_val = T{0};
    size_t left = size_t(-1);
    size_t right = size_t(-1);
    size_t seg_start = 0;
    size_t seg_count = 0;
  };

  std::vector<Node> nodes_;
  std::vector<size_t> seg_indices_;
  std::span<const Segment<T, 2>> segments_;

  static constexpr size_t leaf_size = 8;

public:
  RayShootingKD() = default;

  void build(std::span<const Segment<T, 2>> segments) noexcept {
    segments_ = segments;
    seg_indices_.resize(segments.size());
    std::iota(seg_indices_.begin(), seg_indices_.end(), size_t{0});
    nodes_.clear();
    if (segments.empty()) return;
    nodes_.reserve(segments.size() * 2);
    build_recursive(0, segments.size(), 0);
  }

  [[nodiscard]] std::optional<Point<T, 2>>
  shoot(const Point<T, 2>& origin,
        const Vector<T, 2>& dir) const noexcept {
    if (nodes_.empty()) return std::nullopt;

    T best_t = std::numeric_limits<T>::max();
    Point<T, 2> best_pt;
    shoot_node(0, origin, dir, best_t, best_pt);
    if (best_t == std::numeric_limits<T>::max()) return std::nullopt;
    return best_pt;
  }

private:
  size_t build_recursive(size_t start, size_t count, int depth) noexcept {
    auto box = compute_bbox(start, count);
    if (count <= leaf_size || depth > 24) {
      size_t idx = nodes_.size();
      nodes_.push_back(
          {box, -1, T{0}, size_t(-1), size_t(-1), start, count});
      return idx;
    }

    auto ext = box.extent();
    int axis = (ext[1] > ext[0]) ? 1 : 0;
    if (approx_zero(ext[axis])) {
      size_t idx = nodes_.size();
      nodes_.push_back(
          {box, -1, T{0}, size_t(-1), size_t(-1), start, count});
      return idx;
    }

    auto mid = start + count / 2;
    std::nth_element(
        seg_indices_.begin() + start, seg_indices_.begin() + mid,
        seg_indices_.begin() + start + count,
        [&](size_t ai, size_t bi) noexcept {
          auto center = [&](size_t id, int ax) noexcept -> T {
            auto& s = segments_[id];
            return (s.a()[ax] + s.b()[ax]) / T{2};
          };
          return center(ai, axis) < center(bi, axis);
        });

    T split_val = T{0};
    if (mid < start + count) {
      auto& seg = segments_[seg_indices_[mid]];
      split_val = (seg.a()[axis] + seg.b()[axis]) / T{2};
    }

    size_t left = build_recursive(start, mid - start, depth + 1);
    size_t right = build_recursive(mid, start + count - mid, depth + 1);
    size_t idx = nodes_.size();
    nodes_.push_back({box, axis, split_val, left, right, 0, 0});
    return idx;
  }

  [[nodiscard]] BBox<T, 2> compute_bbox(size_t start,
                                        size_t count) const noexcept {
    BBox<T, 2> box;
    for (size_t i = start; i < start + count; ++i) {
      auto& s = segments_[seg_indices_[i]];
      box.extend(s.a());
      box.extend(s.b());
    }
    return box;
  }

  [[nodiscard]] static bool
  ray_box_intersect(const Point<T, 2>& origin, const Vector<T, 2>& dir,
                    const BBox<T, 2>& box, T& t0, T& t1) noexcept {
    t0 = std::numeric_limits<T>::lowest();
    t1 = std::numeric_limits<T>::max();
    for (int i = 0; i < 2; ++i) {
      T inv = approx_zero(dir[i]) ? std::numeric_limits<T>::max()
                                  : T{1} / dir[i];
      T n = (box.min()[i] - origin[i]) * inv;
      T f = (box.max()[i] - origin[i]) * inv;
      if (n > f) std::swap(n, f);
      t0 = std::max(t0, n);
      t1 = std::min(t1, f);
      if (t0 > t1) return false;
    }
    return true;
  }

  void shoot_node(size_t idx, const Point<T, 2>& origin,
                  const Vector<T, 2>& dir, T& best_t,
                  Point<T, 2>& best_pt) const noexcept {
    const auto& n = nodes_[idx];
    T t0{}, t1{};
    if (!ray_box_intersect(origin, dir, n.box, t0, t1)) return;
    if (t0 > best_t) return;

    if (n.split_axis < 0) {
      for (size_t i = n.seg_start; i < n.seg_start + n.seg_count; ++i) {
        auto& seg = segments_[seg_indices_[i]];
        auto hit = ray_segment_intersect(origin, dir, seg);
        if (hit) {
          T t = Vector<T, 2>(origin, *hit).dot(dir) /
                dir.squared_norm();
          if (t >= 0 && t < best_t) {
            best_t = t;
            best_pt = *hit;
          }
        }
      }
      return;
    }

    int near_idx = n.left;
    int far_idx = n.right;
    if (origin[n.split_axis] > n.split_val) std::swap(near_idx, far_idx);

    shoot_node(near_idx, origin, dir, best_t, best_pt);
    shoot_node(far_idx, origin, dir, best_t, best_pt);
  }

  [[nodiscard]] static std::optional<Point<T, 2>>
  ray_segment_intersect(const Point<T, 2>& origin,
                        const Vector<T, 2>& dir,
                        const Segment<T, 2>& seg) noexcept {
    auto d = seg.direction();
    T denom = cross(dir, d);
    if (approx_zero(denom)) return std::nullopt;

    auto diff = seg.a() - origin;
    T t = cross(diff, d) / denom;
    T u = cross(diff, dir) / denom;

    if (t >= 0 && u >= 0 && u <= T{1})
      return Point<T, 2>{origin + dir * t};
    return std::nullopt;
  }
};

// ============================================================
// 41.3  Ray Shooting in an Arrangement
// ============================================================

template <scalar T>
[[nodiscard]] size_t
ray_shooting_arrangement(const Point<T, 2>& origin,
                         const Vector<T, 2>& dir,
                         const arrangements::Arrangement<T>& arr) noexcept {
  size_t closest_face = 0;
  T best_dist = std::numeric_limits<T>::max();
  size_t best_he = size_t(-1);

  for (size_t i = 0; i < arr.halfedges().size(); i += 2) {
    auto& he = arr.halfedges()[i];
    size_t org = he.origin;
    size_t dst = arr.halfedges()[he.twin].origin;
    if (org == arrangements::npos || dst == arrangements::npos) continue;

    Segment<T, 2> seg(arr.vertices()[org].point,
                      arr.vertices()[dst].point);
    auto hit = RayShootingKD<T>::ray_segment_intersect(origin, dir, seg);
    if (!hit) continue;

    T dist = Vector<T, 2>(origin, *hit).dot(dir) / dir.squared_norm();
    if (dist >= 0 && dist < best_dist) {
      best_dist = dist;
      best_he = i;
    }
  }

  if (best_he == size_t(-1)) return 0;

  return arr.halfedges()[best_he].face;
}

// ============================================================
// 41.4  Plücker Coordinates
// ============================================================

template <scalar T>
[[nodiscard]] std::array<T, 6>
plucker_coordinates(const Line<T, 3>& line) noexcept {
  auto dir = line.direction();
  auto a = line.a();
  Point<T, 3> moment{cross(Vector<T, 3>{}, dir).x(),
                     cross(Vector<T, 3>{}, dir).y(),
                     cross(Vector<T, 3>{}, dir).z()};
  Vector<T, 3> u = dir;
  Vector<T, 3> v = cross(u, Vector<T, 3>{a.x(), a.y(), a.z()});
  return {u.x(), u.y(), u.z(), v.x(), v.y(), v.z()};
}

// ============================================================
// 41.5  Line Intersection via Plücker Coordinates
// ============================================================

template <scalar T>
[[nodiscard]] bool
lines_intersect(const Line<T, 3>& a, const Line<T, 3>& b) noexcept {
  auto [u1, u2, u3, v1, v2, v3] = plucker_coordinates(a);
  auto [w1, w2, w3, x1, x2, x3] = plucker_coordinates(b);

  T perm = u1 * x1 + u2 * x2 + u3 * x3 + v1 * w1 + v2 * w2 + v3 * w3;
  return approx_zero(perm);
}

} // namespace geom
