#pragma once

#include <geom/core/concepts.h>
#include <geom/core/matrix.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace geom {

template <scalar T>
class CoxeterGroup {
public:
  using value_type = T;

  explicit CoxeterGroup(std::vector<std::vector<int>> coxeter_matrix)
      : matrix_(std::move(coxeter_matrix)) {
    n_ = matrix_.size();
    for (const auto& row : matrix_)
      if (row.size() != n_)
        throw std::invalid_argument("Coxeter matrix must be square");
    for (size_t i = 0; i < n_; ++i) {
      if (matrix_[i][i] != 1)
        throw std::invalid_argument("Diagonal entries must be 1");
      for (size_t j = 0; j < n_; ++j)
        if (matrix_[i][j] != matrix_[j][i])
          throw std::invalid_argument("Coxeter matrix must be symmetric");
    }
  }

  [[nodiscard]] size_t order() const {
    return cached_order_;
  }

  [[nodiscard]] std::vector<Matrix<T, 4, 4>> generators() const {
    std::vector<Matrix<T, 4, 4>> gens;
    gens.reserve(n_);

    for (size_t i = 0; i < n_; ++i) {
      Matrix<T, 4, 4> ref = Matrix<T, 4, 4>::identity();
      T angle = pi() / static_cast<T>(std::max(matrix_[i][(i + 1) % n_], 2));
      T cos_a = std::cos(angle);
      T sin_a = std::sin(angle);

      size_t j = (i + 1) % n_;
      ref(j, j) = cos_a;
      ref(j, (j + 1) % n_) = -sin_a;
      ref((j + 1) % n_, j) = sin_a;
      ref((j + 1) % n_, (j + 1) % n_) = cos_a;

      gens.push_back(ref);
    }
    return gens;
  }

  [[nodiscard]] bool is_finite() const {
    if (n_ <= 1) return true;
    if (n_ == 2) return matrix_[0][1] != 0;
    return is_positive_definite_cartan();
  }

  [[nodiscard]] size_t rank() const noexcept { return n_; }

  [[nodiscard]] const std::vector<std::vector<int>>& coxeter_matrix() const noexcept {
    return matrix_;
  }

private:
  size_t n_{};
  std::vector<std::vector<int>> matrix_;
  size_t cached_order_{};

  [[nodiscard]] static constexpr T pi() noexcept {
    if constexpr (std::is_same_v<T, float>) return T(3.14159265358979323846f);
    return T(3.14159265358979323846);
  }

  [[nodiscard]] bool is_positive_definite_cartan() const {
    std::vector<std::vector<T>> cartan(n_, std::vector<T>(n_, T{0}));
    for (size_t i = 0; i < n_; ++i) {
      cartan[i][i] = T{2};
      for (size_t j = 0; j < n_; ++j) {
        if (i == j) continue;
        int m = matrix_[i][j];
        if (m <= 1) {
          cartan[i][j] = T{0};
        } else {
          cartan[i][j] = -T{2} * std::cos(pi() / static_cast<T>(m));
        }
      }
    }

    std::vector<T> diag(n_, T{1});
    for (size_t k = 0; k < n_; ++k) {
      for (size_t i = k + 1; i < n_; ++i) {
        T factor = cartan[i][k] / cartan[k][k];
        for (size_t j = k; j < n_; ++j)
          cartan[i][j] -= factor * cartan[k][j];
      }
      if (cartan[k][k] <= T{0}) return false;
    }
    return true;
  }
};

template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> wythoff_construction(
    const std::vector<T>& ring_nodes,
    const Matrix<T, 4, 4>& coxeter) {
  std::vector<Point<T, 3>> vertices;
  Point<T, 4> seed{T{0}};

  for (size_t i = 0; i < ring_nodes.size() && i < 4; ++i)
    if (ring_nodes[i] != T{0})
      seed[i] = T{1};

  if (seed == Point<T, 4>{T{0}}) {
    seed = Point<T, 4>{T{1}, T{0}, T{0}, T{0}};
  }

  std::vector<Matrix<T, 4, 4>> group;
  group.push_back(Matrix<T, 4, 4>::identity());

  Matrix<T, 4, 4> gen = coxeter;
  for (size_t iter = 0; iter < 12; ++iter) {
    size_t cur = group.size();
    for (size_t i = 0; i < cur; ++i) {
      auto candidate = group[i] * gen;
      bool dup = false;
      for (const auto& g : group)
        if (approx_equal((g - candidate).determinant(), T{0}, T(1e-6))) {
          dup = true;
          break;
        }
      if (!dup) group.push_back(candidate);
    }
    if (group.size() == cur) break;
  }

  std::unordered_set<size_t> seen;
  for (const auto& g : group) {
    auto p4 = g * seed;
    Point<T, 3> p3{p4.x() / p4.w(), p4.y() / p4.w(), p4.z() / p4.w()};

    size_t h = 0;
    for (size_t d = 0; d < 3; ++d) {
      auto bits = std::bit_cast<size_t>(static_cast<int64_t>(p3[d] * T(1e6)));
      h ^= bits + 0x9e3779b9 + (h << 6) + (h >> 2);
    }
    if (seen.insert(h).second)
      vertices.push_back(p3);
  }

  return vertices;
}

template <scalar T>
[[nodiscard]] std::vector<std::vector<Point<T, 3>>> reflection_group_orbits(
    const std::vector<Point<T, 3>>& points,
    const std::vector<Matrix<T, 4, 4>>& generators) {
  if (generators.empty()) {
    std::vector<std::vector<Point<T, 3>>> orbits;
    for (const auto& p : points)
      orbits.push_back({p});
    return orbits;
  }

  std::vector<bool> assigned(points.size(), false);
  std::vector<std::vector<Point<T, 3>>> orbits;

  for (size_t i = 0; i < points.size(); ++i) {
    if (assigned[i]) continue;

    std::vector<Point<T, 3>> orbit;
    std::vector<size_t> stack = {i};
    assigned[i] = true;

    while (!stack.empty()) {
      size_t idx = stack.back();
      stack.pop_back();
      orbit.push_back(points[idx]);

      Point<T, 4> p4{points[idx].x(), points[idx].y(), points[idx].z(), T{1}};

      for (const auto& gen : generators) {
        auto q4 = gen * p4;
        Point<T, 3> q{q4.x() / q4.w(), q4.y() / q4.w(), q4.z() / q4.w()};

        for (size_t j = 0; j < points.size(); ++j) {
          if (assigned[j]) continue;
          if (q.squared_distance(points[j]) < epsilon<T>) {
            assigned[j] = true;
            stack.push_back(j);
          }
        }
      }
    }

    orbits.push_back(std::move(orbit));
  }

  return orbits;
}

} // namespace geom
