#pragma once

#include <geom/core/concepts.h>
#include <geom/core/bbox.h>
#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>
#include <geom/core/transform.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace geom {

// ============================================================
// 39.1  Separating Axis Theorem (2D convex polygons)
// ============================================================

template <scalar T>
[[nodiscard]] bool separating_axis_test(const Polygon<T>& a,
                                        const Polygon<T>& b) noexcept {
  auto project = [](const Polygon<T>& poly,
                    const Vector<T, 2>& axis) noexcept {
    T min_val = std::numeric_limits<T>::max();
    T max_val = std::numeric_limits<T>::lowest();
    for (const auto& v : poly.vertices()) {
      T proj = Vector<T, 2>(v).dot(axis);
      min_val = std::min(min_val, proj);
      max_val = std::max(max_val, proj);
    }
    return std::pair{min_val, max_val};
  };

  auto check_axes = [&](const Polygon<T>& p1,
                        const Polygon<T>& p2) noexcept {
    for (size_t i = 0; i < p1.size(); ++i) {
      auto e = p1.edge(i).direction();
      Vector<T, 2> axis{-e.y(), e.x()};
      if (approx_zero(axis.squared_norm())) continue;
      auto [min1, max1] = project(p1, axis);
      auto [min2, max2] = project(p2, axis);
      if (max1 < min2 || max2 < min1) return false;
    }
    return true;
  };

  return check_axes(a, b) && check_axes(b, a);
}

// ============================================================
// 39.2  GJK Overlap Test (2D convex polygons)
// ============================================================

namespace detail {

template <scalar T>
[[nodiscard]] Point<T, 2> gjk_support(const Polygon<T>& poly,
                                       const Vector<T, 2>& dir) noexcept {
  T best = Vector<T, 2>(poly[0]).dot(dir);
  Point<T, 2> pt = poly[0];
  for (const auto& v : poly.vertices()) {
    T d = Vector<T, 2>(v).dot(dir);
    if (d > best) {
      best = d;
      pt = v;
    }
  }
  return pt;
}

template <scalar T>
[[nodiscard]] Vector<T, 2> triple_cross(const Vector<T, 2>& a,
                                        const Vector<T, 2>& b,
                                        const Vector<T, 2>& c) noexcept {
  return cross(a, b) * c - cross(a, c) * b;
}

} // namespace detail

template <scalar T>
[[nodiscard]] bool gjk_collision(const Polygon<T>& a,
                                 const Polygon<T>& b) noexcept {
  auto support = [&](const Vector<T, 2>& dir) noexcept -> Point<T, 2> {
    return detail::gjk_support(a, dir) - detail::gjk_support(b, -dir);
  };

  Vector<T, 2> d{1, 0};
  auto p = support(d);
  if (approx_zero(Vector<T, 2>(p).squared_norm())) return true;

  std::array<Point<T, 2>, 3> s{p, p, p};
  int n = 1;
  d = -Vector<T, 2>(p);

  for (int iter = 0; iter < 64; ++iter) {
    p = support(d);
    if (Vector<T, 2>(p).dot(d) < 0) return false;

    if (n == 1) {
      s[1] = s[0];
      s[0] = p;
      n = 2;
      Vector<T, 2> ab(s[1], s[0]);
      Vector<T, 2> ao = -Vector<T, 2>(s[1]);
      d = cross(ab, ao) > 0 ? Vector<T, 2>{-ab.y(), ab.x()}
                            : Vector<T, 2>{ab.y(), -ab.x()};
    } else if (n == 2) {
      s[2] = p;
      n = 3;
      auto& a = s[0];
      auto& b = s[1];
      auto& c = s[2];
      Vector<T, 2> ab(a, b), ac(a, c), ao = -Vector<T, 2>(a);
      T abc = cross(ab, ac);
      T v = cross(ab, ao);
      T w = cross(ao, ac);
      if (abc > 0 ? (v >= 0 && w >= 0 && v + w <= abc)
                  : (v <= 0 && w <= 0 && v + w >= abc))
        return true;

      Vector<T, 2> bc(b, c), ca(c, a);
      auto bo = -Vector<T, 2>(b);
      auto co = -Vector<T, 2>(c);

      if (cross(bc, bo) >= 0) {
        if (cross(ca, co) >= 0) {
          s[0] = c;
          s[1] = a;
        } else {
          s[0] = a;
          s[1] = b;
        }
      } else {
        s[0] = b;
        s[1] = c;
      }
      n = 2;
      Vector<T, 2> nv(s[1], s[0]);
      Vector<T, 2> no = -Vector<T, 2>(s[1]);
      d = cross(nv, no) > 0 ? Vector<T, 2>{-nv.y(), nv.x()}
                            : Vector<T, 2>{nv.y(), -nv.x()};
    }
  }
  return false;
}

// ============================================================
// 39.3  Closest Points Between 3D Segments
// ============================================================

template <scalar T>
[[nodiscard]] std::pair<Point<T, 3>, Point<T, 3>>
closest_points_segments(const Segment<T, 3>& a,
                        const Segment<T, 3>& b) noexcept {
  auto d1 = a.direction();
  auto d2 = b.direction();
  auto r = a.a() - b.a();

  T a_dot = d1.dot(d1);
  T b_dot = d1.dot(d2);
  T c = d2.dot(d2);
  T d = d1.dot(r);
  T e = d2.dot(r);

  T denom = a_dot * c - b_dot * b_dot;
  T t = T{0};
  T u = T{0};

  if (approx_zero(denom)) {
    t = T{0};
    u = approx_zero(c) ? T{0} : e / c;
  } else {
    t = (b_dot * e - c * d) / denom;
    u = (a_dot * e - b_dot * d) / denom;
  }

  auto clamp = [](T& val) noexcept {
    if (val < 0) val = 0;
    if (val > 1) val = 1;
  };
  clamp(t);
  clamp(u);

  auto pa = a.point_at(t);
  auto pb = b.point_at(u);

  auto project = [](T& param, const Vector<T, 3>& dir,
                     const Point<T, 3>& fixed,
                     const Point<T, 3>& other) noexcept {
    T len_sq = dir.squared_norm();
    if (approx_zero(len_sq)) return;
    T np = dir.dot(other - fixed) / len_sq;
    if (np < 0) np = 0;
    if (np > 1) np = 1;
    param = np;
  };

  if (approx_zero(t) || approx_equal(t, T{1})) {
    project(u, d2, b.a(), pa);
    pb = b.point_at(u);
  }
  if (approx_zero(u) || approx_equal(u, T{1})) {
    project(t, d1, a.a(), pb);
    pa = a.point_at(t);
  }

  return {pa, pb};
}

// ============================================================
// 39.4  OBB Overlap Test (3D, SAT with 15 axes)
// ============================================================

template <scalar T>
[[nodiscard]] bool obb_collision(const BBox<T, 3>& a,
                                 const BBox<T, 3>& b,
                                 const Transform3D<T>& ta,
                                 const Transform3D<T>& tb) noexcept {
  auto get_axes = [](const Transform3D<T>& t) noexcept {
    auto m = t.matrix();
    return std::array{Vector<T, 3>{m(0, 0), m(1, 0), m(2, 0)},
                      Vector<T, 3>{m(0, 1), m(1, 1), m(2, 1)},
                      Vector<T, 3>{m(0, 2), m(1, 2), m(2, 2)}};
  };

  auto get_center = [](const Transform3D<T>& t) noexcept -> Point<T, 3> {
    auto m = t.matrix();
    T w = m(3, 3);
    if (approx_zero(w)) return Point<T, 3>{};
    return Point<T, 3>{m(0, 3) / w, m(1, 3) / w, m(2, 3) / w};
  };

  auto u = get_axes(ta);
  auto v = get_axes(tb);
  Point<T, 3> ca = get_center(ta);
  Point<T, 3> cb = get_center(tb);
  Vector<T, 3> t_vec(cb, ca);

  Vector<T, 3> ha{(a.max().x() - a.min().x()) / T{2},
                  (a.max().y() - a.min().y()) / T{2},
                  (a.max().z() - a.min().z()) / T{2}};
  Vector<T, 3> hb{(b.max().x() - b.min().x()) / T{2},
                  (b.max().y() - b.min().y()) / T{2},
                  (b.max().z() - b.min().z()) / T{2}};

  auto overlap = [&](const Vector<T, 3>& axis) noexcept -> bool {
    T len_sq = axis.squared_norm();
    if (approx_zero(len_sq)) return true;
    Vector<T, 3> n = axis / std::sqrt(len_sq);
    T ra = std::abs(n.dot(u[0])) * ha.x() + std::abs(n.dot(u[1])) * ha.y()
         + std::abs(n.dot(u[2])) * ha.z();
    T rb = std::abs(n.dot(v[0])) * hb.x() + std::abs(n.dot(v[1])) * hb.y()
         + std::abs(n.dot(v[2])) * hb.z();
    return std::abs(n.dot(t_vec)) <= ra + rb;
  };

  for (int i = 0; i < 3; ++i)
    if (!overlap(u[i])) return false;
  for (int i = 0; i < 3; ++i)
    if (!overlap(v[i])) return false;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      if (!overlap(cross(u[i], v[j]))) return false;

  return true;
}

// ============================================================
// 39.5  Bounding Volume Hierarchy
// ============================================================

template <scalar T>
class BVH {
  struct Node {
    BBox<T, 3> box;
    size_t left = size_t(-1);
    size_t right = size_t(-1);
    size_t prim_start = 0;
    size_t prim_count = 0;
  };

  std::vector<Node> nodes_;
  std::vector<size_t> prim_indices_;
  std::span<const Polygon<T>> meshes_;

  static constexpr size_t leaf_size = 4;

  struct BuildData {
    size_t start;
    size_t count;
    int depth;
  };

public:
  BVH() = default;

  void build(std::span<const Polygon<T>> meshes) noexcept {
    meshes_ = meshes;
    prim_indices_.resize(meshes.size());
    std::iota(prim_indices_.begin(), prim_indices_.end(), size_t{0});
    nodes_.clear();
    if (meshes.empty()) return;
    nodes_.reserve(meshes.size() * 2);
    build_recursive(0, meshes.size(), 0);
  }

  [[nodiscard]] std::optional<T>
  intersect_ray(const Point<T, 3>& origin,
                const Vector<T, 3>& dir) const noexcept {
    T best_t = std::numeric_limits<T>::max();
    if (!nodes_.empty())
      intersect_ray_node(0, origin, dir, best_t);
    if (best_t == std::numeric_limits<T>::max()) return std::nullopt;
    return best_t;
  }

  [[nodiscard]] std::vector<std::pair<size_t, size_t>>
  intersect(const BVH& other) const noexcept {
    std::vector<std::pair<size_t, size_t>> pairs;
    if (nodes_.empty() || other.nodes_.empty()) return pairs;
    intersect_bvh(0, other, 0, pairs);
    return pairs;
  }

private:
  size_t build_recursive(size_t start, size_t count, int depth) noexcept {
    auto box = compute_bbox(start, count);
    if (count <= leaf_size || depth > 32) {
      size_t idx = nodes_.size();
      nodes_.push_back({box, size_t(-1), size_t(-1), start, count});
      return idx;
    }

    auto ext = box.extent();
    int axis = 0;
    if (ext[1] > ext[0]) axis = 1;
    if (ext[2] > ext[axis]) axis = 2;
    if (approx_zero(ext[axis])) {
      size_t idx = nodes_.size();
      nodes_.push_back({box, size_t(-1), size_t(-1), start, count});
      return idx;
    }

    auto mid = start + count / 2;
    std::nth_element(prim_indices_.begin() + start,
                     prim_indices_.begin() + mid,
                     prim_indices_.begin() + start + count,
                     [&](size_t ai, size_t bi) noexcept {
                       auto pc = [&](size_t id) noexcept -> T {
                         if (meshes_[id].size() == 0) return T{0};
                         return meshes_[id][0][axis];
                       };
                       return pc(ai) < pc(bi);
                     });

    size_t left = build_recursive(start, mid - start, depth + 1);
    size_t right = build_recursive(mid, start + count - mid, depth + 1);
    size_t idx = nodes_.size();
    nodes_.push_back({box, left, right, 0, 0});
    return idx;
  }

  [[nodiscard]] BBox<T, 3> compute_bbox(size_t start,
                                        size_t count) const noexcept {
    BBox<T, 3> box;
    for (size_t i = start; i < start + count; ++i) {
      for (const auto& v : meshes_[prim_indices_[i]].vertices())
        box.extend(Point<T, 3>{v.x(), v.y(), T{0}});
    }
    return box;
  }

  [[nodiscard]] static bool
  ray_box_intersect(const Point<T, 3>& origin, const Vector<T, 3>& dir,
                    const BBox<T, 3>& box, T& t0, T& t1) noexcept {
    t0 = std::numeric_limits<T>::lowest();
    t1 = std::numeric_limits<T>::max();
    for (int i = 0; i < 3; ++i) {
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

  void intersect_ray_node(size_t idx, const Point<T, 3>& origin,
                          const Vector<T, 3>& dir,
                          T& best_t) const noexcept {
    const auto& n = nodes_[idx];
    T t0{}, t1{};
    if (!ray_box_intersect(origin, dir, n.box, t0, t1)) return;
    if (t0 > best_t) return;

    if (n.left == size_t(-1)) {
      for (size_t i = n.prim_start; i < n.prim_start + n.prim_count; ++i) {
        auto t = ray_polygon_hit(meshes_[prim_indices_[i]], origin, dir);
        if (t && *t < best_t) best_t = *t;
      }
      return;
    }
    size_t first = t0 <= t1 ? n.left : n.right;
    size_t second = t0 <= t1 ? n.right : n.left;
    intersect_ray_node(first, origin, dir, best_t);
    intersect_ray_node(second, origin, dir, best_t);
  }

  [[nodiscard]] std::optional<T>
  ray_polygon_hit(const Polygon<T>& poly, const Point<T, 3>& origin,
                  const Vector<T, 3>& dir) const noexcept {
    if (poly.size() < 3) return std::nullopt;
    Plane<T> plane(Point<T, 3>{poly[0].x(), poly[0].y(), T{0}},
                   Vector<T, 3>{T{0}, T{0}, T{1}});
    auto hit = plane.intersect(Line<T, 3>(origin, origin + dir));
    if (!hit) return std::nullopt;
    T dist = Vector<T, 3>(origin, *hit).dot(dir.normalized());
    if (dist < 0) return std::nullopt;
    if (poly.contains(Point<T, 2>{hit->x(), hit->y()})) return dist;
    return std::nullopt;
  }

  void intersect_bvh(size_t na, const BVH& other, size_t nb,
                     std::vector<std::pair<size_t, size_t>>& pairs) const
      noexcept {
    const auto& a = nodes_[na];
    const auto& b = other.nodes_[nb];
    if (!a.box.intersects(b.box)) return;

    bool leaf_a = (a.left == size_t(-1));
    bool leaf_b = (b.left == size_t(-1));

    if (leaf_a && leaf_b) {
      for (size_t i = a.prim_start; i < a.prim_start + a.prim_count; ++i)
        for (size_t j = b.prim_start; j < b.prim_start + b.prim_count; ++j)
          pairs.emplace_back(prim_indices_[i], other.prim_indices_[j]);
      return;
    }

    if (leaf_a || (!leaf_b && a.box.volume() >= b.box.volume())) {
      intersect_bvh(na, other, b.left, pairs);
      intersect_bvh(na, other, b.right, pairs);
    } else {
      intersect_bvh(a.left, other, nb, pairs);
      intersect_bvh(a.right, other, nb, pairs);
    }
  }
};

} // namespace geom
