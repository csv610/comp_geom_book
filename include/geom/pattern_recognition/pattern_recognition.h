#pragma once

#include <geom/core/concepts.h>
#include <geom/core/line.h>
#include <geom/core/matrix.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {
namespace pattern_recognition {

template <scalar T, size_t Dim>
std::vector<size_t> k_means(
    std::span<const Point<T, Dim>> points,
    size_t k,
    size_t max_iters) {
  size_t n = points.size();
  if (k == 0 || n == 0) return {};
  if (k > n) k = n;
  std::vector<size_t> labels(n);
  std::vector<Point<T, Dim>> centroids(k);
  std::mt19937 rng{std::random_device{}()};
  for (size_t i = 0; i < k; ++i)
    centroids[i] = points[i % n];
  for (size_t iter = 0; iter < max_iters; ++iter) {
    bool changed = false;
    for (size_t i = 0; i < n; ++i) {
      size_t best = 0;
      T best_dist = points[i].squared_distance(centroids[0]);
      for (size_t j = 1; j < k; ++j) {
        T d = points[i].squared_distance(centroids[j]);
        if (d < best_dist) { best_dist = d; best = j; }
      }
      if (labels[i] != best) { labels[i] = best; changed = true; }
    }
    if (!changed) break;
    std::vector<size_t> counts(k, 0);
    std::vector<Point<T, Dim>> new_centroids(k);
    for (size_t i = 0; i < n; ++i) {
      new_centroids[labels[i]] += points[i];
      ++counts[labels[i]];
    }
    for (size_t j = 0; j < k; ++j)
      if (counts[j] > 0)
        new_centroids[j] = new_centroids[j] / static_cast<T>(counts[j]);
    centroids = std::move(new_centroids);
  }
  return labels;
}

template <scalar T, size_t Dim>
std::vector<size_t> k_means_pp(
    std::span<const Point<T, Dim>> points,
    size_t k) {
  size_t n = points.size();
  if (k == 0 || n == 0) return {};
  if (k > n) k = n;
  std::mt19937 rng{std::random_device{}()};
  std::vector<Point<T, Dim>> centroids;
  centroids.reserve(k);
  std::uniform_int_distribution<size_t> init_dist(0, n - 1);
  centroids.push_back(points[init_dist(rng)]);
  std::vector<T> min_dists(n, std::numeric_limits<T>::max());
  for (size_t c = 1; c < k; ++c) {
    T total = T{0};
    for (size_t i = 0; i < n; ++i) {
      T d = points[i].squared_distance(centroids.back());
      if (d < min_dists[i]) min_dists[i] = d;
      total += min_dists[i];
    }
    if (approx_zero(total)) break;
    std::uniform_real_distribution<T> dist(T{0}, total);
    T r = dist(rng);
    T accum = T{0};
    size_t selected = n - 1;
    for (size_t i = 0; i < n; ++i) {
      accum += min_dists[i];
      if (r <= accum) { selected = i; break; }
    }
    centroids.push_back(points[selected]);
  }
  k = centroids.size();
  std::vector<size_t> labels(n);
  for (size_t iter = 0; iter < 100; ++iter) {
    bool changed = false;
    for (size_t i = 0; i < n; ++i) {
      size_t best = 0;
      T best_dist = points[i].squared_distance(centroids[0]);
      for (size_t j = 1; j < k; ++j) {
        T d = points[i].squared_distance(centroids[j]);
        if (d < best_dist) { best_dist = d; best = j; }
      }
      if (labels[i] != best) { labels[i] = best; changed = true; }
    }
    if (!changed) break;
    std::vector<size_t> counts(k, 0);
    std::vector<Point<T, Dim>> new_centroids(k);
    for (size_t i = 0; i < n; ++i) {
      new_centroids[labels[i]] += points[i];
      ++counts[labels[i]];
    }
    for (size_t j = 0; j < k; ++j)
      if (counts[j] > 0)
        new_centroids[j] = new_centroids[j] / static_cast<T>(counts[j]);
    centroids = std::move(new_centroids);
  }
  return labels;
}

namespace detail {

template <scalar T, size_t Dim>
void eigen_decompose_2x2(
    const Matrix<T, 2, 2>& m,
    Vector<T, 2>& eval1, Vector<T, 2>& eval2,
    T& e1, T& e2) {
  T a = m(0, 0), b = m(0, 1), c = m(1, 1);
  T tr = a + c;
  T det = a * c - b * b;
  T disc = tr * tr - T{4} * det;
  if (disc < T{0}) disc = T{0};
  e1 = (tr + std::sqrt(disc)) / T{2};
  e2 = (tr - std::sqrt(disc)) / T{2};
  if (approx_zero(e1 - e2) || std::abs(b) < epsilon<T>) {
    eval1 = Vector<T, 2>{T{1}, T{0}};
    eval2 = Vector<T, 2>{T{0}, T{1}};
  } else {
    eval1 = Vector<T, 2>{b, e1 - a}.normalized();
    eval2 = Vector<T, 2>{b, e2 - a}.normalized();
  }
}

template <scalar T, size_t Dim>
Vector<T, Dim> power_iteration(const Matrix<T, Dim, Dim>& m, size_t iters = 100) {
  Vector<T, Dim> v;
  for (size_t i = 0; i < Dim; ++i) v[i] = T{1};
  for (size_t k = 0; k < iters; ++k) {
    Vector<T, Dim> w = m * v;
    T nrm = w.norm();
    if (approx_zero(nrm)) break;
    v = w / nrm;
  }
  return v;
}

} // namespace detail

template <scalar T, size_t Dim>
  requires floating_point<T>
std::pair<std::vector<Point<T, Dim>>, Vector<T, Dim>>
principal_component_analysis(std::span<const Point<T, Dim>> points) {
  size_t n = points.size();
  if (n == 0) return {{}, Vector<T, Dim>{}};
  Point<T, Dim> mean{};
  for (const auto& p : points) mean += p;
  mean = mean / static_cast<T>(n);
  if constexpr (Dim == 2) {
    Matrix<T, 2, 2> cov{};
    for (const auto& p : points) {
      Vector<T, 2> d{p[0] - mean[0], p[1] - mean[1]};
      cov(0, 0) += d.x() * d.x();
      cov(0, 1) += d.x() * d.y();
      cov(1, 1) += d.y() * d.y();
    }
    T inv_n = T{1} / static_cast<T>(n - 1);
    cov(0, 0) *= inv_n; cov(0, 1) *= inv_n;
    cov(1, 0) = cov(0, 1); cov(1, 1) *= inv_n;
    Vector<T, 2> e1, e2;
    T l1, l2;
    detail::eigen_decompose_2x2(cov, e1, e2, l1, l2);
    return {{
      Point<T, 2>{e1.x(), e1.y()},
      Point<T, 2>{e2.x(), e2.y()}
    }, Vector<T, Dim>(mean)};
  } else {
    Matrix<T, Dim, Dim> cov{};
    for (const auto& p : points) {
      Vector<T, Dim> d;
      for (size_t i = 0; i < Dim; ++i) d[i] = p[i] - mean[i];
      for (size_t i = 0; i < Dim; ++i)
        for (size_t j = 0; j < Dim; ++j)
          cov(i, j) += d[i] * d[j];
    }
    T inv_n = T{1} / static_cast<T>(n - 1);
    for (size_t i = 0; i < Dim; ++i)
      for (size_t j = 0; j < Dim; ++j)
        cov(i, j) *= inv_n;
    std::vector<Point<T, Dim>> eigenvectors(Dim);
    Matrix<T, Dim, Dim> remaining = cov;
    for (size_t k = 0; k < Dim; ++k) {
      Vector<T, Dim> ev = detail::power_iteration(remaining);
      T eval = remaining(0, 0);
      for (size_t i = 1; i < Dim; ++i)
        eval = std::max(eval, remaining(i, i));
      for (size_t i = 0; i < Dim; ++i)
        eigenvectors[k][i] = ev[i];
      for (size_t i = 0; i < Dim; ++i)
        for (size_t j = 0; j < Dim; ++j)
          remaining(i, j) -= eval * ev[i] * ev[j];
    }
    return {eigenvectors, Vector<T, Dim>(mean)};
  }
}

template <scalar T, size_t Dim>
  requires floating_point<T>
Line<T, Dim> linear_discriminant_analysis(
    std::span<const Point<T, Dim>> points_a,
    std::span<const Point<T, Dim>> points_b) {
  size_t na = points_a.size();
  size_t nb = points_b.size();
  if (na == 0 || nb == 0) return {};
  Point<T, Dim> mean_a{}, mean_b{};
  for (const auto& p : points_a) mean_a += p;
  for (const auto& p : points_b) mean_b += p;
  mean_a = mean_a / static_cast<T>(na);
  mean_b = mean_b / static_cast<T>(nb);
  Matrix<T, Dim, Dim> sw{}; // within-class scatter
  for (const auto& p : points_a) {
    Vector<T, Dim> d;
    for (size_t i = 0; i < Dim; ++i) d[i] = p[i] - mean_a[i];
    for (size_t i = 0; i < Dim; ++i)
      for (size_t j = 0; j < Dim; ++j)
        sw(i, j) += d[i] * d[j];
  }
  for (const auto& p : points_b) {
    Vector<T, Dim> d;
    for (size_t i = 0; i < Dim; ++i) d[i] = p[i] - mean_b[i];
    for (size_t i = 0; i < Dim; ++i)
      for (size_t j = 0; j < Dim; ++j)
        sw(i, j) += d[i] * d[j];
  }
  Vector<T, Dim> diff;
  for (size_t i = 0; i < Dim; ++i)
    diff[i] = mean_b[i] - mean_a[i];
  if constexpr (Dim == 2) {
    T det = sw(0, 0) * sw(1, 1) - sw(0, 1) * sw(1, 0);
    if (approx_zero(det))
      return Line<T, Dim>(mean_a, mean_a + Point<T, Dim>{diff.x(), diff.y()});
    T inv_det = T{1} / det;
    Vector<T, Dim> dir{
        inv_det * (sw(1, 1) * diff[0] - sw(0, 1) * diff[1]),
        inv_det * (sw(0, 0) * diff[1] - sw(1, 0) * diff[0])};
    return Line<T, Dim>(mean_a, mean_a + Point<T, Dim>{dir.x(), dir.y()});
  } else {
    auto sw_inv = sw.inverse();
    Vector<T, Dim> dir;
    for (size_t i = 0; i < Dim; ++i)
      for (size_t j = 0; j < Dim; ++j)
        dir[i] += sw_inv(i, j) * diff[j];
    Point<T, Dim> dir_pt;
    for (size_t i = 0; i < Dim; ++i) dir_pt[i] = dir[i];
    return Line<T, Dim>(mean_a, mean_a + dir_pt);
  }
}

template <scalar T, size_t Dim>
size_t k_nearest_neighbor_classifier(
    std::span<const Point<T, Dim>> training,
    std::span<const size_t> labels,
    const Point<T, Dim>& query,
    size_t k) {
  size_t n = training.size();
  if (n == 0 || k == 0) return 0;
  if (k > n) k = n;
  std::vector<std::pair<T, size_t>> dists;
  dists.reserve(n);
  for (size_t i = 0; i < n; ++i)
    dists.emplace_back(query.squared_distance(training[i]), labels[i]);
  std::ranges::nth_element(dists, dists.begin() + static_cast<ptrdiff_t>(k - 1),
      [](const auto& a, const auto& b) { return a.first < b.first; });
  std::map<size_t, size_t> votes;
  for (size_t i = 0; i < k; ++i)
    ++votes[dists[i].second];
  size_t best_label = 0;
  size_t best_count = 0;
  for (const auto& [label, count] : votes) {
    if (count > best_count) {
      best_count = count;
      best_label = label;
    }
  }
  return best_label;
}

} // namespace pattern_recognition
} // namespace geom
