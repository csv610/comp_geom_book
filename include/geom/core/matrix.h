#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <format>
#include <numeric>
#include <stdexcept>

namespace geom {

template <geom::scalar T, size_t R, size_t C>
  requires(R >= 1 && C >= 1)
class Matrix {
  std::array<std::array<T, C>, R> data_{};

public:
  using value_type = T;
  static constexpr size_t rows = R;
  static constexpr size_t cols = C;

  constexpr Matrix() noexcept = default;

  constexpr Matrix(std::initializer_list<std::initializer_list<T>> list) {
    assert(list.size() == R);
    size_t i = 0;
    for (const auto& row : list) {
      assert(row.size() == C);
      size_t j = 0;
      for (const auto& val : row)
        data_[i][j++] = val;
      ++i;
    }
  }

  [[nodiscard]] static constexpr Matrix identity() noexcept
    requires(R == C)
  {
    Matrix m;
    for (size_t i = 0; i < R; ++i)
      m.data_[i][i] = T{1};
    return m;
  }

  [[nodiscard]] static constexpr Matrix zero() noexcept {
    return Matrix{};
  }

  [[nodiscard]] constexpr T& operator()(size_t r, size_t c) noexcept {
    return data_[r][c];
  }

  [[nodiscard]] constexpr const T& operator()(size_t r, size_t c) const noexcept {
    return data_[r][c];
  }

  [[nodiscard]] constexpr auto& operator[](size_t r) noexcept { return data_[r]; }
  [[nodiscard]] constexpr const auto& operator[](size_t r) const noexcept { return data_[r]; }

  [[nodiscard]] constexpr auto begin() noexcept { return data_.begin(); }
  [[nodiscard]] constexpr auto begin() const noexcept { return data_.begin(); }
  [[nodiscard]] constexpr auto end() noexcept { return data_.end(); }
  [[nodiscard]] constexpr auto end() const noexcept { return data_.end(); }

  [[nodiscard]] constexpr Matrix<T, C, R> transpose() const noexcept {
    Matrix<T, C, R> result;
    for (size_t i = 0; i < R; ++i)
      for (size_t j = 0; j < C; ++j)
        result(j, i) = data_[i][j];
    return result;
  }

  Matrix& operator+=(const Matrix& other) noexcept {
    for (size_t i = 0; i < R; ++i)
      for (size_t j = 0; j < C; ++j)
        data_[i][j] += other.data_[i][j];
    return *this;
  }

  Matrix& operator-=(const Matrix& other) noexcept {
    for (size_t i = 0; i < R; ++i)
      for (size_t j = 0; j < C; ++j)
        data_[i][j] -= other.data_[i][j];
    return *this;
  }

  Matrix& operator*=(T scalar) noexcept {
    for (auto& row : data_)
      for (auto& val : row)
        val *= scalar;
    return *this;
  }

  [[nodiscard]] constexpr Matrix operator+(const Matrix& other) const noexcept {
    auto r = *this; r += other; return r;
  }
  [[nodiscard]] constexpr Matrix operator-(const Matrix& other) const noexcept {
    auto r = *this; r -= other; return r;
  }
  [[nodiscard]] constexpr Matrix operator-() const noexcept {
    auto r = *this; r *= T{-1}; return r;
  }
  [[nodiscard]] constexpr Matrix operator*(T scalar) const noexcept {
    auto r = *this; r *= scalar; return r;
  }
  friend constexpr Matrix operator*(T scalar, const Matrix& m) noexcept {
    return m * scalar;
  }

  template <size_t OC>
  [[nodiscard]] constexpr Matrix<T, R, OC> operator*(const Matrix<T, C, OC>& other) const noexcept {
    Matrix<T, R, OC> result;
    for (size_t i = 0; i < R; ++i)
      for (size_t j = 0; j < OC; ++j)
        for (size_t k = 0; k < C; ++k)
          result(i, j) += data_[i][k] * other(k, j);
    return result;
  }

  [[nodiscard]] constexpr Point<T, R> operator*(const Point<T, C>& p) const noexcept
    requires(C <= 4)
  {
    Point<T, R> result;
    for (size_t i = 0; i < R; ++i) {
      result[i] = T{0};
      for (size_t j = 0; j < C; ++j)
        result[i] += data_[i][j] * p[j];
    }
    return result;
  }

  [[nodiscard]] constexpr Vector<T, R> operator*(const Vector<T, C>& v) const noexcept
    requires(C <= 4)
  {
    Vector<T, R> result;
    for (size_t i = 0; i < R; ++i) {
      T sum = T{0};
      for (size_t j = 0; j < C; ++j)
        sum += data_[i][j] * v[j];
      result[i] = sum;
    }
    return result;
  }

  [[nodiscard]] constexpr T determinant() const noexcept
    requires(R == C)
  {
    if constexpr (R == 1) {
      return data_[0][0];
    } else if constexpr (R == 2) {
      return data_[0][0] * data_[1][1] - data_[0][1] * data_[1][0];
    } else if constexpr (R == 3) {
      return data_[0][0] * (data_[1][1] * data_[2][2] - data_[1][2] * data_[2][1])
           - data_[0][1] * (data_[1][0] * data_[2][2] - data_[1][2] * data_[2][0])
           + data_[0][2] * (data_[1][0] * data_[2][1] - data_[1][1] * data_[2][0]);
    } else {
      return gaussian_determinant();
    }
  }

  [[nodiscard]] constexpr Matrix inverse() const noexcept
    requires(R == C)
  {
    if constexpr (R == 2) {
      T det = determinant();
      if (approx_zero(det)) return *this;
      T inv_det = T{1} / det;
      return Matrix{
        { data_[1][1] * inv_det, -data_[0][1] * inv_det },
        {-data_[1][0] * inv_det,  data_[0][0] * inv_det }
      };
    } else if constexpr (R == 3) {
      T det = determinant();
      if (approx_zero(det)) return *this;
      T inv_det = T{1} / det;
      Matrix result;
      result(0,0) = (data_[1][1]*data_[2][2] - data_[1][2]*data_[2][1]) * inv_det;
      result(0,1) = (data_[0][2]*data_[2][1] - data_[0][1]*data_[2][2]) * inv_det;
      result(0,2) = (data_[0][1]*data_[1][2] - data_[0][2]*data_[1][1]) * inv_det;
      result(1,0) = (data_[1][2]*data_[2][0] - data_[1][0]*data_[2][2]) * inv_det;
      result(1,1) = (data_[0][0]*data_[2][2] - data_[0][2]*data_[2][0]) * inv_det;
      result(1,2) = (data_[0][2]*data_[1][0] - data_[0][0]*data_[1][2]) * inv_det;
      result(2,0) = (data_[1][0]*data_[2][1] - data_[1][1]*data_[2][0]) * inv_det;
      result(2,1) = (data_[0][1]*data_[2][0] - data_[0][0]*data_[2][1]) * inv_det;
      result(2,2) = (data_[0][0]*data_[1][1] - data_[0][1]*data_[1][0]) * inv_det;
      return result;
    } else {
      return gaussian_inverse();
    }
  }

  [[nodiscard]] constexpr T trace() const noexcept
    requires(R == C)
  {
    T tr = T{0};
    for (size_t i = 0; i < R; ++i)
      tr += data_[i][i];
    return tr;
  }

  [[nodiscard]] constexpr auto operator<=>(const Matrix&) const = default;
  [[nodiscard]] constexpr bool operator==(const Matrix&) const = default;

private:
  [[nodiscard]] T gaussian_determinant() const noexcept
    requires(R == C && R > 3)
  {
    auto m = *this;
    T det = T{1};
    for (size_t i = 0; i < R; ++i) {
      size_t pivot = i;
      for (size_t k = i + 1; k < R; ++k)
        if (std::abs(m.data_[k][i]) > std::abs(m.data_[pivot][i]))
          pivot = k;
      if (approx_zero(m.data_[pivot][i])) return T{0};
      if (pivot != i) {
        std::swap(m.data_[i], m.data_[pivot]);
        det = -det;
      }
      det *= m.data_[i][i];
      for (size_t k = i + 1; k < R; ++k) {
        T factor = m.data_[k][i] / m.data_[i][i];
        for (size_t j = i; j < C; ++j)
          m.data_[k][j] -= factor * m.data_[i][j];
      }
    }
    return det;
  }

  [[nodiscard]] Matrix gaussian_inverse() const noexcept
    requires(R == C && R > 3)
  {
    Matrix m = *this;
    Matrix inv = identity();
    for (size_t i = 0; i < R; ++i) {
      size_t pivot = i;
      for (size_t k = i + 1; k < R; ++k)
        if (std::abs(m.data_[k][i]) > std::abs(m.data_[pivot][i]))
          pivot = k;
      if (approx_zero(m.data_[pivot][i])) return *this;
      if (pivot != i) {
        std::swap(m.data_[i], m.data_[pivot]);
        std::swap(inv.data_[i], inv.data_[pivot]);
      }
      T piv_val = m.data_[i][i];
      for (size_t j = 0; j < C; ++j) {
        m.data_[i][j] /= piv_val;
        inv.data_[i][j] /= piv_val;
      }
      for (size_t k = 0; k < R; ++k) {
        if (k == i) continue;
        T factor = m.data_[k][i];
        for (size_t j = 0; j < C; ++j) {
          m.data_[k][j] -= factor * m.data_[i][j];
          inv.data_[k][j] -= factor * inv.data_[i][j];
        }
      }
    }
    return inv;
  }
};

template <scalar T, size_t N>
using SquareMatrix = Matrix<T, N, N>;

template <scalar T>
using Matrix2x2 = Matrix<T, 2, 2>;
template <scalar T>
using Matrix3x3 = Matrix<T, 3, 3>;
template <scalar T>
using Matrix4x4 = Matrix<T, 4, 4>;

using Matrix2x2f = Matrix2x2<float>;
using Matrix2x2d = Matrix2x2<double>;
using Matrix3x3f = Matrix3x3<float>;
using Matrix3x3d = Matrix3x3<double>;
using Matrix4x4f = Matrix4x4<float>;
using Matrix4x4d = Matrix4x4<double>;

} // namespace geom

template <geom::scalar T, size_t R, size_t C>
struct std::formatter<geom::Matrix<T, R, C>> : std::formatter<std::string> {
  auto format(const geom::Matrix<T, R, C>& m, auto& ctx) const {
    std::string s = "[";
    for (size_t i = 0; i < R; ++i) {
      if (i > 0) s += " ";
      s += "[";
      for (size_t j = 0; j < C; ++j) {
        if (j > 0) s += ", ";
        s += std::format("{}", m(i, j));
      }
      s += "]";
      if (i < R - 1) s += "\n";
    }
    s += "]";
    return std::formatter<std::string>::format(s, ctx);
  }
};
