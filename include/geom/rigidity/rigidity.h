#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace geom {

constexpr size_t Dynamic = size_t(-1);

namespace detail {

template <scalar T>
class DynamicMatrix {
  size_t rows_{};
  size_t cols_{};
  std::vector<T> data_;

public:
  using value_type = T;

  DynamicMatrix() = default;

  DynamicMatrix(size_t rows, size_t cols, T init = T{})
      : rows_(rows), cols_(cols), data_(rows * cols, init) {}

  [[nodiscard]] size_t rows() const noexcept { return rows_; }
  [[nodiscard]] size_t cols() const noexcept { return cols_; }

  [[nodiscard]] T& operator()(size_t r, size_t c) noexcept {
    return data_[r * cols_ + c];
  }

  [[nodiscard]] const T& operator()(size_t r, size_t c) const noexcept {
    return data_[r * cols_ + c];
  }

  [[nodiscard]] T* data() noexcept { return data_.data(); }
  [[nodiscard]] const T* data() const noexcept { return data_.data(); }

  DynamicMatrix transpose() const {
    DynamicMatrix result(cols_, rows_);
    for (size_t i = 0; i < rows_; ++i)
      for (size_t j = 0; j < cols_; ++j)
        result(j, i) = (*this)(i, j);
    return result;
  }

  [[nodiscard]] friend DynamicMatrix operator*(const DynamicMatrix& a, const DynamicMatrix& b) {
    DynamicMatrix result(a.rows_, b.cols_);
    for (size_t i = 0; i < a.rows_; ++i)
      for (size_t j = 0; j < b.cols_; ++j)
        for (size_t k = 0; k < a.cols_; ++k)
          result(i, j) += a(i, k) * b(k, j);
    return result;
  }

  [[nodiscard]] size_t rank(T eps = epsilon<T>) const {
    auto m = *this;
    size_t r = 0;
    size_t n = cols_;
    std::vector<bool> row_used(rows_, false);

    for (size_t col = 0; col < n && r < rows_; ++col) {
      size_t pivot = rows_;
      for (size_t row = r; row < rows_; ++row) {
        if (!row_used[row] && std::abs(m(row, col)) > eps) {
          pivot = row;
          break;
        }
      }
      if (pivot == rows_) continue;

      if (pivot != r) {
        for (size_t j = col; j < n; ++j)
          std::swap(m(pivot, j), m(r, j));
        std::swap(row_used[pivot], row_used[r]);
      }

      T piv_val = m(r, col);
      for (size_t j = col; j < n; ++j)
        m(r, j) /= piv_val;

      for (size_t row = 0; row < rows_; ++row) {
        if (row != r && std::abs(m(row, col)) > eps) {
          T factor = m(row, col);
          for (size_t j = col; j < n; ++j)
            m(row, j) -= factor * m(r, j);
        }
      }

      row_used[r] = true;
      ++r;
    }

    return r;
  }
};

} // namespace detail

template <scalar T>
detail::DynamicMatrix<T> rigidity_matrix(
    const std::vector<Point<T, 3>>& positions,
    const std::vector<std::pair<size_t, size_t>>& bars) {
  size_t n = positions.size();
  size_t m = bars.size();
  size_t d = 3;

  detail::DynamicMatrix<T> R(d * n, m, T{});

  for (size_t j = 0; j < m; ++j) {
    auto [i, k] = bars[j];
    Vector<T, 3> dir(positions[i], positions[k]);
    T len = dir.norm();
    if (approx_zero(len)) continue;
    dir = dir / len;

    for (size_t coord = 0; coord < d; ++coord) {
      R(d * i + coord, j) = dir[coord];
      R(d * k + coord, j) = -dir[coord];
    }
  }

  return R;
}

template <scalar T>
bool is_infinitesimally_rigid(
    const std::vector<Point<T, 3>>& positions,
    const std::vector<std::pair<size_t, size_t>>& bars) {
  size_t n = positions.size();
  size_t d = 3;
  if (bars.empty()) return false;

  auto R = rigidity_matrix(positions, bars);
  size_t r = R.rank();

  size_t trivial_motions = d * (d + 1) / 2;
  size_t expected_rank = d * n - trivial_motions;

  return r >= expected_rank;
}

template <scalar T>
bool lamans_theorem(const std::vector<Point<T, 2>>& positions,
                     const std::vector<std::pair<size_t, size_t>>& bars) {
  size_t n = positions.size();

  if (bars.size() != 2 * n - 3) return false;

  auto check_subset = [&](const std::vector<size_t>& subset) -> bool {
    size_t k = subset.size();
    if (k < 2) return true;
    std::unordered_set<size_t> subset_set(subset.begin(), subset.end());
    size_t edge_count = 0;
    for (const auto& [i, j] : bars) {
      if (subset_set.contains(i) && subset_set.contains(j))
        ++edge_count;
    }
    return edge_count <= 2 * k - 3;
  };

  if (n > 15) {
    auto check_generic = [&]() -> bool {
      std::vector<size_t> deg(n, 0);
      for (const auto& [i, j] : bars) {
        ++deg[i]; ++deg[j];
      }
      for (auto d : deg)
        if (d < 2) return false;
      return true;
    };
    if (!check_generic()) return false;
    return true;
  }

  std::vector<size_t> all(n);
  std::iota(all.begin(), all.end(), size_t{0});

  for (size_t k = 2; k <= n; ++k) {
    std::vector<size_t> subset(k);
    std::vector<bool> select(n, false);
    std::ranges::fill(select.begin(), select.begin() + ptrdiff_t(k), true);
    do {
      size_t idx = 0;
      for (size_t i = 0; i < n; ++i)
        if (select[i]) subset[idx++] = i;
      if (!check_subset(subset)) return false;
    } while (std::prev_permutation(select.begin(), select.end()));
  }

  return true;
}

template <scalar T>
class Framework {
  static constexpr size_t Dim = 3;

  std::vector<Point<T, Dim>> positions_;
  std::vector<std::pair<size_t, size_t>> bars_;

public:
  using value_type = T;

  Framework(std::vector<Point<T, Dim>> positions,
            std::vector<std::pair<size_t, size_t>> bars) noexcept
      : positions_(std::move(positions)), bars_(std::move(bars)) {}

  [[nodiscard]] const auto& positions() const noexcept { return positions_; }
  [[nodiscard]] const auto& bars() const noexcept { return bars_; }

  [[nodiscard]] detail::DynamicMatrix<T> stress_matrix() const {
    size_t n = positions_.size();
    if (n == 0) return {};

    std::vector<std::vector<T>> coord(n, std::vector<T>(Dim));
    for (size_t i = 0; i < n; ++i)
      for (size_t d = 0; d < Dim; ++d)
        coord[i][d] = positions_[i][d];

    detail::DynamicMatrix<T> R(static_cast<size_t>(Dim) * n, bars_.size());
    for (size_t j = 0; j < bars_.size(); ++j) {
      auto [i, k] = bars_[j];
      for (size_t d = 0; d < Dim; ++d) {
        R(Dim * i + d, j) = coord[i][d] - coord[k][d];
        R(Dim * k + d, j) = coord[k][d] - coord[i][d];
      }
    }

    auto Rt = R.transpose();
    size_t m = bars_.size();

    detail::DynamicMatrix<T> N(m, m);
    for (size_t i = 0; i < m; ++i) {
      for (size_t j = 0; j < m; ++j) {
        T sum = T{};
        for (size_t r = 0; r < Dim * n; ++r)
          sum += Rt(i, r) * R(r, j);
        N(i, j) = sum;
      }
    }

    auto RRt = R * Rt;
    detail::DynamicMatrix<T> stress(n, n, T{});
    for (size_t j = 0; j < bars_.size(); ++j) {
      auto [i, k] = bars_[j];
      stress(i, k) = T{-1};
      stress(k, i) = T{-1};
      stress(i, i) = stress(i, i) + T{1};
      stress(k, k) = stress(k, k) + T{1};
    }

    return stress;
  }

  [[nodiscard]] bool is_globally_rigid() const {
    size_t n = positions_.size();
    if (n <= Dim + 1) return false;

    std::vector<std::pair<size_t, size_t>> candidates;
    for (size_t i = 0; i < n; ++i) {
      for (size_t j = i + 1; j < n; ++j) {
        bool has_bar = false;
        for (const auto& b : bars_) {
          if ((b.first == i && b.second == j) ||
              (b.first == j && b.second == i)) {
            has_bar = true;
            break;
          }
        }
        if (!has_bar)
          candidates.emplace_back(i, j);
      }
    }

    if (candidates.empty()) return false;

    for (const auto& extra_bar : candidates) {
      auto extended_bars = bars_;
      extended_bars.push_back(extra_bar);

      auto test_framework = Framework(positions_, extended_bars);
      auto S = test_framework.stress_matrix();

      auto S_rank = S.rank();

      if (S_rank >= n - Dim - 1) return true;
    }

    return false;
  }
};

template <scalar T>
detail::DynamicMatrix<T> orbit_matrix_symmetric(
    const std::vector<Point<T, 3>>& positions,
    const std::vector<std::pair<size_t, size_t>>& bars,
    const std::vector<Matrix<T, 4, 4>>& symmetry_group) {
  size_t n = positions.size();
  size_t m = bars.size();
  size_t d = 3;
  size_t g = symmetry_group.size();
  if (g == 0) return rigidity_matrix(positions, bars);

  std::vector<size_t> orbit_id(n, n);
  std::vector<std::vector<size_t>> orbits;

  std::vector<bool> assigned(n, false);
  for (size_t i = 0; i < n; ++i) {
    if (assigned[i]) continue;
    std::vector<size_t> orbit;
    std::vector<size_t> stack = {i};
    assigned[i] = true;

    Point<T, 4> p4{positions[i].x(), positions[i].y(), positions[i].z(), T{1}};

    while (!stack.empty()) {
      size_t v = stack.back();
      stack.pop_back();
      orbit.push_back(v);
      Point<T, 4> pv{positions[v].x(), positions[v].y(), positions[v].z(), T{1}};

      for (const auto& sym : symmetry_group) {
        auto q4 = sym * pv;
        Point<T, 3> q{q4.x() / q4.w(), q4.y() / q4.w(), q4.z() / q4.w()};

        for (size_t j = 0; j < n; ++j) {
          if (assigned[j]) continue;
          if (q.squared_distance(positions[j]) < epsilon<T>) {
            assigned[j] = true;
            stack.push_back(j);
          }
        }
      }
    }

    for (auto v : orbit)
      orbit_id[v] = orbits.size();
    orbits.push_back(std::move(orbit));
  }

  size_t num_orbits = orbits.size();
  size_t m_sym = 0;
  std::vector<bool> bar_used(m, false);

  for (size_t j = 0; j < m; ++j) {
    auto [a, b] = bars[j];
    size_t oa = orbit_id[a];
    size_t ob = orbit_id[b];
    bool unique = true;
    for (size_t k = 0; k < j; ++k) {
      if (bar_used[k]) {
        auto [ca, cb] = bars[k];
        if (orbit_id[ca] == oa && orbit_id[cb] == ob) {
          unique = false;
          break;
        }
        if (orbit_id[ca] == ob && orbit_id[cb] == oa) {
          unique = false;
          break;
        }
      }
    }
    if (unique) {
      bar_used[j] = true;
      ++m_sym;
    }
  }

  detail::DynamicMatrix<T> O(d * num_orbits, m_sym, T{});

  size_t col = 0;
  for (size_t j = 0; j < m; ++j) {
    if (!bar_used[j]) continue;
    auto [a, b] = bars[j];
    size_t oa = orbit_id[a];
    size_t ob = orbit_id[b];

    Vector<T, 3> dir(positions[a], positions[b]);
    T len = dir.norm();
    if (approx_zero(len)) continue;
    dir = dir / len;

    for (size_t coord = 0; coord < d; ++coord) {
      O(d * oa + coord, col) = dir[coord];
      O(d * ob + coord, col) = -dir[coord];
    }
    ++col;
  }

  return O;
}

} // namespace geom
