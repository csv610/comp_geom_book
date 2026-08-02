#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>
#include <geom/core/polygon.h>
#include <geom/core/concepts.h>
#include <geom/polytope/polytope.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

namespace detail {

template <scalar T>
[[nodiscard]] Point<T, 2> support(const Polygon<T>& poly, const Point<T, 2>& dir) {
  size_t best = 0;
  T best_dot = dir.dot(poly[0]);
  for (size_t i = 1; i < poly.size(); ++i) {
    T d = dir.dot(poly[i]);
    if (d > best_dot) { best_dot = d; best = i; }
  }
  return poly[best];
}

template <scalar T>
[[nodiscard]] Point<T, 2> minkowski_diff_support(
    const Polygon<T>& a, const Polygon<T>& b, const Point<T, 2>& dir) {
  return support(a, dir) - support(b, -dir);
}

} // namespace detail

template <scalar T>
[[nodiscard]] bool gjk_intersection(const Polygon<T>& a, const Polygon<T>& b) {
  auto d = a.centroid() - b.centroid();
  if (approx_zero(d.squared_norm(), epsilon<T>))
    d = Point<T, 2>{T{1}, T{0}};

  auto p = detail::minkowski_diff_support(a, b, d);
  d = -p;

  std::vector<Point<T, 2>> simplex{p};

  for (size_t iter = 0; iter < 64; ++iter) {
    p = detail::minkowski_diff_support(a, b, d);
    if (p.dot(d) < T{0}) return false;

    simplex.push_back(p);

    if (simplex.size() == 2) {
      auto ab = simplex[1] - simplex[0];
      d = cross(ab, Point<T, 2>{-ab.y(), ab.x()});
      if (d.dot(Point<T, 2>{T{0}} - simplex[0]) < T{0})
        d = -d;
    } else if (simplex.size() == 3) {
      auto c = simplex[2];
      auto b = simplex[1];
      auto a = simplex[0];

      auto ab = b - a;
      auto ac = c - a;
      auto ao = Point<T, 2>{T{0}} - a;

      auto abc = cross(ab, ac);
      if (std::abs(abc) <= epsilon<T>) return false;

      auto ab_perp = cross(ab, abc);
      auto ac_perp = cross(abc, ac);

      if (ab_perp.dot(ao) > T{0}) {
        simplex = {a, b};
        d = ab_perp;
      } else if (ac_perp.dot(ao) > T{0}) {
        simplex = {a, c};
        d = ac_perp;
      } else {
        return true;
      }
    } else {
      d = -p;
    }
  }

  return false;
}

template <scalar T>
[[nodiscard]] T gjk_distance(const Polygon<T>& a, const Polygon<T>& b) {
  auto d = a.centroid() - b.centroid();
  if (approx_zero(d.squared_norm(), epsilon<T>))
    d = Point<T, 2>{T{1}, T{0}};

  auto p = detail::minkowski_diff_support(a, b, d);
  d = -p;

  std::vector<Point<T, 2>> simplex{p};
  T min_dist = p.norm();
  T dist_sq = p.squared_norm();

  for (size_t iter = 0; iter < 64; ++iter) {
    p = detail::minkowski_diff_support(a, b, d);
    if (p.dot(d) < T{0}) return min_dist;

    simplex.push_back(p);

    if (simplex.size() == 2) {
      auto ab = simplex[1] - simplex[0];
      T t = -simplex[0].dot(ab) / ab.squared_norm();
      if (t <= T{0}) {
        dist_sq = simplex[0].squared_norm();
        d = -simplex[0];
        min_dist = std::min(min_dist, std::sqrt(dist_sq + epsilon<T>));
        simplex = {simplex[0]};
      } else if (t >= T{1}) {
        dist_sq = simplex[1].squared_norm();
        d = -simplex[1];
        min_dist = std::min(min_dist, std::sqrt(dist_sq + epsilon<T>));
        simplex = {simplex[1]};
      } else {
        auto closest = simplex[0] + ab * t;
        dist_sq = closest.squared_norm();
        d = -closest;
        min_dist = std::min(min_dist, std::sqrt(dist_sq + epsilon<T>));
      }
    } else if (simplex.size() == 3) {
      auto c = simplex[2];
      auto b = simplex[1];
      auto a = simplex[0];

      auto ab = b - a;
      auto ac = c - a;

      T ab2 = ab.squared_norm();
      T ac2 = ac.squared_norm();
      T ab_dot_ac = ab.dot(ac);
      T a_dot_ab = a.dot(ab);
      T a_dot_ac = a.dot(ac);
      T det = ab2 * ac2 - ab_dot_ac * ab_dot_ac;

      if (det > epsilon<T>) {
        T u = (ac2 * a_dot_ab - ab_dot_ac * a_dot_ac) / det;
        T v = (ab2 * a_dot_ac - ab_dot_ac * a_dot_ab) / det;
        if (u >= T{0} && v >= T{0} && u + v <= T{1}) {
          auto closest = a + ab * u + ac * v;
          dist_sq = closest.squared_norm();
          min_dist = std::min(min_dist, std::sqrt(dist_sq + epsilon<T>));
          if (approx_zero(dist_sq, epsilon<T>)) return T{0};
          return std::sqrt(dist_sq + epsilon<T>);
        }
      }

      auto ao = -a;
      auto ab_perp = cross(ab, cross(ab, ac));
      if (ab_perp.dot(ao) > T{0}) {
        simplex = {a, b};
        d = ab_perp;
      } else {
        auto ac_perp = cross(cross(ab, ac), ac);
        if (ac_perp.dot(ao) > T{0}) {
          simplex = {a, c};
          d = ac_perp;
        } else {
          return T{0};
        }
      }
    } else {
      d = -p;
    }
  }

  return min_dist;
}

template <scalar T>
[[nodiscard]] T minkowski_sum_volume(const Polytope<T>& a, const Polytope<T>& b) {
  auto verts_a = a.vertices();
  auto verts_b = b.vertices();
  if (verts_a.empty() || verts_b.empty()) return T{0};

  std::vector<Point<T, 3>> sum_verts;
  sum_verts.reserve(verts_a.size() * verts_b.size());
  for (const auto& va : verts_a)
    for (const auto& vb : verts_b)
      sum_verts.push_back(va + vb);

  auto centroid = std::accumulate(sum_verts.begin(), sum_verts.end(),
                                   Point<T, 3>{T{0}}) /
                  static_cast<T>(sum_verts.size());

  T volume = T{0};
  for (size_t i = 0; i + 2 < sum_verts.size(); ++i)
    for (size_t j = i + 1; j + 1 < sum_verts.size(); ++j)
      for (size_t k = j + 1; k < sum_verts.size(); ++k) {
        auto a0 = sum_verts[i] - centroid;
        auto a1 = sum_verts[j] - centroid;
        auto a2 = sum_verts[k] - centroid;
        T tet_vol = std::abs(cross(a0, a1).dot(a2)) / T{6};
        volume += tet_vol;
      }

  return volume;
}

template <scalar T>
[[nodiscard]] std::optional<Point<T, 2>> seidel_lp(
    const Matrix<T, 2, 3>& constraints,
    const Vector<T, 3>& objective) {
  auto make_halfplane = [](const std::array<T, 3>& row) -> std::array<T, 3> {
    T len = std::sqrt(row[0] * row[0] + row[1] * row[1]);
    if (approx_zero(len)) return row;
    return {row[0] / len, row[1] / len, row[2] / len};
  };

  constexpr size_t N = 2;
  std::array<std::array<T, 3>, N> hp;
  for (size_t i = 0; i < N; ++i)
    hp[i] = make_halfplane({constraints(i, 0), constraints(i, 1), constraints(i, 2)});

  auto intersect_x_range = [&]() -> std::optional<std::pair<T, T>> {
    T lo = -std::numeric_limits<T>::max();
    T hi = std::numeric_limits<T>::max();
    for (size_t i = 0; i < N; ++i) {
      if (approx_zero(hp[i][1], epsilon<T>)) {
        T x_bound = hp[i][2] / hp[i][0];
        if (hp[i][0] > T{0}) hi = std::min(hi, x_bound);
        else lo = std::max(lo, x_bound);
      }
    }
    if (lo > hi + epsilon<T>) return std::nullopt;
    return std::pair{lo, hi};
  };

  auto x_range = intersect_x_range();
  if (!x_range) return std::nullopt;

  std::vector<std::pair<T, size_t>> lines;
  for (size_t i = 0; i < N; ++i) {
    if (approx_zero(hp[i][1], epsilon<T>)) continue;
    T m = -hp[i][0] / hp[i][1];
    T b = hp[i][2] / hp[i][1];
    lines.emplace_back(m, i);
  }

  std::ranges::sort(lines);

  if (lines.empty()) {
    T x = (x_range->first > -std::numeric_limits<T>::max())
              ? x_range->first
              : T{0};
    T y = T{0};
    for (size_t i = 0; i < N; ++i) {
      if (approx_zero(hp[i][1], epsilon<T>)) continue;
      T yi = (hp[i][2] - hp[i][0] * x) / hp[i][1];
      y = std::max(y, yi);
    }
    return Point<T, 2>{x, y};
  }

  auto [m_last, idx_last] = lines.back();
  auto& [a, b, c] = hp[idx_last];
  T x_opt = T{0};
  bool found = false;

  for (auto& [m, idx] : lines) {
    if (&m == &m_last) break;
    T denom = m - m_last;
    if (approx_zero(denom)) continue;
    T xi = (hp[idx_last][2] - a) / (a + m_last);
    T yi = (hp[idx][2] - hp[idx][0] * xi) / hp[idx][1];

    if (xi >= x_range->first - epsilon<T> && xi <= x_range->second + epsilon<T> &&
        yi >= T{0}) {
      x_opt = xi;
      found = true;
    }
  }

  if (!found) {
    x_opt = x_range->first > -std::numeric_limits<T>::max() ? x_range->first : T{0};
  }

  T y_opt = T{0};
  for (size_t i = 0; i < N; ++i) {
    if (approx_zero(hp[i][1], epsilon<T>)) continue;
    T yi = (hp[i][2] - hp[i][0] * x_opt) / hp[i][1];
    y_opt = std::max(y_opt, yi);
  }

  return Point<T, 2>{x_opt, y_opt};
}

template <scalar T>
[[nodiscard]] std::pair<Point<T, 3>, T> maximum_inscribed_ball(const Polytope<T>& p) {
  auto verts = p.vertices();
  if (verts.empty()) return {Point<T, 3>{T{0}}, T{0}};

  Point<T, 3> center = std::accumulate(verts.begin(), verts.end(),
                                         Point<T, 3>{T{0}}) /
                        static_cast<T>(verts.size());

  T radius = std::numeric_limits<T>::max();
  auto faces = p.face_lattice();

  for (const auto& face : faces) {
    if (face.size() < 3) continue;
    auto e1 = verts[face[1]] - verts[face[0]];
    auto e2 = verts[face[2]] - verts[face[0]];
    auto n = cross(e1, e2);
    T n_len = n.norm();
    if (approx_zero(n_len)) continue;
    n = n / n_len;

    T d = T{0};
    for (size_t vi : face)
      d = std::max(d, n.dot(verts[vi]));

    T dist = d - n.dot(center);
    radius = std::min(radius, dist);
  }

  return {center, std::max(radius, T{0})};
}

} // namespace geom
