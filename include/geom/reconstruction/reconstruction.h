#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/line.h>
#include <geom/core/plane.h>
#include <geom/core/matrix.h>
#include <geom/core/transform.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <ranges>
#include <span>
#include <tuple>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] Transform3D<T> icp_registration(
    std::span<const Point<T, 3>> source,
    std::span<const Point<T, 3>> target,
    size_t max_iters,
    T tol) {
  if (source.empty() || target.empty())
    return Transform3D<T>::identity();

  auto R = Matrix<T, 3, 3>::identity();
  auto t = Vector<T, 3>::zero();
  T prev_error = std::numeric_limits<T>::max();

  for (size_t iter = 0; iter < max_iters; ++iter) {
    std::vector<std::pair<Point<T, 3>, Point<T, 3>>> pairs;
    pairs.reserve(source.size());

    for (const auto& s : source) {
      Point<T, 3> transformed_s = R * s + t;
      size_t best_idx = 0;
      T best_dist = (transformed_s - target[0]).squared_norm();
      for (size_t j = 1; j < target.size(); ++j) {
        T d = (transformed_s - target[j]).squared_norm();
        if (d < best_dist) { best_dist = d; best_idx = j; }
      }
      pairs.emplace_back(s, target[best_idx]);
    }

    Point<T, 3> src_centroid{}, tgt_centroid{};
    for (const auto& [s, tgt] : pairs) {
      src_centroid = src_centroid + s;
      tgt_centroid = tgt_centroid + tgt;
    }
    T inv_n = T{1} / static_cast<T>(pairs.size());
    src_centroid = src_centroid * inv_n;
    tgt_centroid = tgt_centroid * inv_n;

    Matrix<T, 3, 3> H;
    for (const auto& [s, tgt] : pairs) {
      auto q = s - src_centroid;
      auto p = tgt - tgt_centroid;
      for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
          H(i, j) += q[i] * p[j];
    }

    auto U = H;
    auto V = H;
    for (size_t i = 0; i < 3; ++i)
      for (size_t j = 0; j < 3; ++j)
        V(i, j) = H(j, i);

    auto R_new = V * U;
    if (R_new.determinant() < T{0})
      for (size_t i = 0; i < 3; ++i)
        V(i, 2) = -V(i, 2);
    R_new = V * U;

    Vector<T, 3> t_new(tgt_centroid - R_new * src_centroid);

    T error = T{0};
    for (const auto& [s, tgt] : pairs) {
      auto diff = (R_new * s + t_new) - tgt;
      error += diff.squared_norm();
    }
    error /= static_cast<T>(pairs.size());

    R = R_new;
    t = t_new;

    if (std::abs(prev_error - error) < tol) break;
    prev_error = error;
  }

  Matrix<T, 4, 4> mat = Matrix<T, 4, 4>::identity();
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      mat(i, j) = R(i, j);
  for (size_t i = 0; i < 3; ++i)
    mat(i, 3) = t[i];

  return Transform3D<T>(mat);
}

template <scalar T, size_t Dim>
[[nodiscard]] std::pair<Matrix<T, Dim, Dim>, Point<T, Dim>> procrustes_analysis(
    std::span<const Point<T, Dim>> source,
    std::span<const Point<T, Dim>> target) {
  if (source.empty() || target.empty())
    return {Matrix<T, Dim, Dim>::identity(), Point<T, Dim>{}};

  Point<T, Dim> src_centroid{}, tgt_centroid{};
  for (const auto& p : source) src_centroid = src_centroid + p;
  for (const auto& p : target) tgt_centroid = tgt_centroid + p;
  T inv_n = T{1} / static_cast<T>(source.size());
  src_centroid = src_centroid * inv_n;
  tgt_centroid = tgt_centroid * inv_n;

  Matrix<T, Dim, Dim> H;
  for (size_t k = 0; k < source.size(); ++k) {
    auto q = source[k] - src_centroid;
    auto p = target[k] - tgt_centroid;
    for (size_t i = 0; i < Dim; ++i)
      for (size_t j = 0; j < Dim; ++j)
        H(i, j) += q[i] * p[j];
  }

  auto U = H;
  auto V = H;
  for (size_t i = 0; i < Dim; ++i)
    for (size_t j = 0; j < Dim; ++j)
      V(i, j) = H(j, i);

  auto R = V * U;

  auto translation = tgt_centroid - R * src_centroid;
  return {R, translation};
}

template <scalar T>
[[nodiscard]] Line<T, 2> ransac_line_fit(
    std::span<const Point<T, 2>> points,
    size_t max_iters,
    T inlier_threshold) {
  if (points.size() < 2)
    return Line<T, 2>{};

  std::mt19937_64 rng{42};
  Line<T, 2> best_line;
  size_t best_inliers = 0;

  T thresh_sq = inlier_threshold * inlier_threshold;

  for (size_t iter = 0; iter < max_iters; ++iter) {
    std::uniform_int_distribution<size_t> dist(0, points.size() - 1);
    size_t i1 = dist(rng);
    size_t i2 = dist(rng);
    if (i1 == i2) continue;

    Line<T, 2> candidate(points[i1], points[i2]);
    size_t inliers = 0;
    for (const auto& p : points)
      if (candidate.squared_distance(p) <= thresh_sq)
        ++inliers;

    if (inliers > best_inliers) {
      best_inliers = inliers;
      best_line = candidate;
    }
  }

  return best_line;
}

template <scalar T>
[[nodiscard]] Plane<T> ransac_plane_fit(
    std::span<const Point<T, 3>> points,
    size_t max_iters,
    T inlier_threshold) {
  if (points.size() < 3)
    return Plane<T>{};

  std::mt19937_64 rng{42};
  Plane<T> best_plane;
  size_t best_inliers = 0;

  T thresh_sq = inlier_threshold * inlier_threshold;

  for (size_t iter = 0; iter < max_iters; ++iter) {
    std::uniform_int_distribution<size_t> dist(0, points.size() - 1);
    size_t i1 = dist(rng);
    size_t i2 = dist(rng);
    size_t i3 = dist(rng);
    if (i1 == i2 || i1 == i3 || i2 == i3) continue;

    auto candidate = Plane<T>::through_point(points[i1], points[i2], points[i3]);
    size_t inliers = 0;
    for (const auto& p : points) {
      T d = candidate.signed_distance(p);
      if (d * d <= thresh_sq)
        ++inliers;
    }

    if (inliers > best_inliers) {
      best_inliers = inliers;
      best_plane = candidate;
    }
  }

  return best_plane;
}

} // namespace geom
