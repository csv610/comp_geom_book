#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>


#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace geom {

template <scalar T>
class ExteriorVector {
  size_t grade_;
  std::vector<T> comp_;

public:
  using value_type = T;

  constexpr ExteriorVector() noexcept : grade_(0) {}

  explicit constexpr ExteriorVector(size_t grade, std::vector<T> components) noexcept
      : grade_(grade), comp_(std::move(components)) {}

  [[nodiscard]] constexpr size_t grade() const noexcept { return grade_; }

  [[nodiscard]] constexpr std::span<const T> components() const noexcept {
    return comp_;
  }

  [[nodiscard]] constexpr size_t dimension() const noexcept {
    return comp_.size();
  }

  [[nodiscard]] constexpr ExteriorVector wedge(const ExteriorVector& other) const {
    if (grade_ + other.grade_ > 3)
      return ExteriorVector(grade_ + other.grade_, std::vector<T>(1, T{}));

    size_t n = 3;
    auto basis_index = [](size_t g, size_t i) -> size_t {
      if (g == 1) return i;
      if (g == 2) {
        if (i == 0) return 0;
        if (i == 1) return 1;
        return 2;
      }
      return 0;
    };

    if (grade_ == 0) {
      return ExteriorVector(other.grade_, other.comp_);
    }
    if (other.grade_ == 0) {
      return ExteriorVector(grade_, comp_);
    }

    if (grade_ == 1 && other.grade_ == 1) {
      std::vector<T> c(n, T{});
      c[0] = comp_[0] * other.comp_[1] - comp_[1] * other.comp_[0];
      c[1] = comp_[1] * other.comp_[2] - comp_[2] * other.comp_[1];
      c[2] = comp_[0] * other.comp_[2] - comp_[2] * other.comp_[0];
      return ExteriorVector(2, std::move(c));
    }

    if (grade_ == 1 && other.grade_ == 2) {
      std::vector<T> c(1, T{});
      c[0] = comp_[0] * other.comp_[0]
           - comp_[1] * other.comp_[1]
           + comp_[2] * other.comp_[2];
      return ExteriorVector(3, std::move(c));
    }

    if (grade_ == 2 && other.grade_ == 1) {
      std::vector<T> c(1, T{});
      c[0] = comp_[0] * other.comp_[0]
           - comp_[1] * other.comp_[1]
           + comp_[2] * other.comp_[2];
      return ExteriorVector(3, std::move(c));
    }

    return ExteriorVector(grade_ + other.grade_, std::vector<T>(1, T{}));
  }

  ExteriorVector& operator+=(const ExteriorVector& other) {
    if (grade_ != other.grade_)
      throw std::invalid_argument("Cannot add exterior vectors of different grades");
    if (comp_.size() != other.comp_.size())
      comp_.resize(std::max(comp_.size(), other.comp_.size()), T{});
    for (size_t i = 0; i < other.comp_.size(); ++i)
      comp_[i] += other.comp_[i];
    return *this;
  }

  ExteriorVector& operator-=(const ExteriorVector& other) {
    if (grade_ != other.grade_)
      throw std::invalid_argument("Cannot subtract exterior vectors of different grades");
    if (comp_.size() != other.comp_.size())
      comp_.resize(std::max(comp_.size(), other.comp_.size()), T{});
    for (size_t i = 0; i < other.comp_.size(); ++i)
      comp_[i] -= other.comp_[i];
    return *this;
  }

  [[nodiscard]] constexpr ExteriorVector operator+(const ExteriorVector& other) const {
    auto r = *this; r += other; return r;
  }

  [[nodiscard]] constexpr ExteriorVector operator-(const ExteriorVector& other) const {
    auto r = *this; r -= other; return r;
  }

  [[nodiscard]] constexpr ExteriorVector operator*(T scalar) const noexcept {
    std::vector<T> c(comp_.size());
    for (size_t i = 0; i < comp_.size(); ++i)
      c[i] = comp_[i] * scalar;
    return ExteriorVector(grade_, std::move(c));
  }

  friend constexpr ExteriorVector operator*(T scalar, const ExteriorVector& v) noexcept {
    return v * scalar;
  }
};

template <scalar T>
[[nodiscard]] constexpr T bracket(const std::array<Point<T, 2>, 3>& points) noexcept {
  return orientation(points[0], points[1], points[2]);
}

template <scalar T>
[[nodiscard]] constexpr T bracket(const std::array<Point<T, 3>, 4>& points) noexcept {
  return orientation(points[0], points[1], points[2], points[3]);
}

template <scalar T>
[[nodiscard]] std::array<T, 6> plucker_line(const Point<T, 3>& p, const Point<T, 3>& q) noexcept {
  Vector<T, 3> dir(p, q);
  Vector<T, 3> moment(p, q);
  moment = cross(dir, Vector<T, 3>(p));
  return {dir.x(), dir.y(), dir.z(), moment.x(), moment.y(), moment.z()};
}

template <scalar T>
[[nodiscard]] bool plucker_intersect(const std::array<T, 6>& l1,
                                      const std::array<T, 6>& l2) noexcept {
  T dir_dot = l1[0] * l2[3] + l1[1] * l2[4] + l1[2] * l2[5]
            + l2[0] * l1[3] + l2[1] * l1[4] + l2[2] * l1[5];
  return approx_zero(dir_dot);
}

template <scalar T>
[[nodiscard]] ExteriorVector<T> cayley_algebra_product(
    const std::vector<ExteriorVector<T>>& factors) {
  if (factors.empty()) return ExteriorVector<T>(0, std::vector<T>{T{1}});

  auto result = factors[0];
  for (size_t i = 1; i < factors.size(); ++i)
    result = result.wedge(factors[i]);
  return result;
}

} // namespace geom
