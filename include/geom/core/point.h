#pragma once

#include <geom/core/concepts.h>
#include <array>
#include <compare>
#include <concepts>
#include <format>
#include <functional>
#include <iostream>
#include <math.h>
#include <numeric>
#include <span>
#include <stdexcept>

namespace geom {

template <scalar T, size_t D>
  requires(D >= 2)
class Point {
  std::array<T, D> coords_;

public:
  using value_type = T;
  static constexpr size_t dimension = D;

  constexpr Point() noexcept
    requires(D > 0)
    : coords_{}
  {
  }

  explicit constexpr Point(const T& val) noexcept
    requires(D > 0)
  {
    coords_.fill(val);
  }

  constexpr Point(std::initializer_list<T> list) {
    if (list.size() != D)
      throw std::invalid_argument("Wrong number of coordinates");
    std::ranges::copy(list, coords_.begin());
  }

  template <typename... Args>
    requires(sizeof...(Args) == D && (std::convertible_to<Args, T> && ...))
  explicit constexpr Point(Args... args) noexcept
      : coords_{static_cast<T>(args)...} {
  }

  [[nodiscard]] constexpr const T& x() const noexcept
    requires(D >= 1)
  { return coords_[0]; }
  [[nodiscard]] constexpr T& x() noexcept
    requires(D >= 1)
  { return coords_[0]; }

  [[nodiscard]] constexpr const T& y() const noexcept
    requires(D >= 2)
  { return coords_[1]; }
  [[nodiscard]] constexpr T& y() noexcept
    requires(D >= 2)
  { return coords_[1]; }

  [[nodiscard]] constexpr const T& z() const noexcept
    requires(D >= 3)
  { return coords_[2]; }
  [[nodiscard]] constexpr T& z() noexcept
    requires(D >= 3)
  { return coords_[2]; }

  [[nodiscard]] constexpr const T& w() const noexcept
    requires(D >= 4)
  { return coords_[3]; }
  [[nodiscard]] constexpr T& w() noexcept
    requires(D >= 4)
  { return coords_[3]; }

  [[nodiscard]] constexpr const T& operator[](size_t i) const noexcept { return coords_[i]; }
  [[nodiscard]] constexpr T& operator[](size_t i) noexcept { return coords_[i]; }

  [[nodiscard]] constexpr auto begin() noexcept { return coords_.begin(); }
  [[nodiscard]] constexpr auto begin() const noexcept { return coords_.begin(); }
  [[nodiscard]] constexpr auto end() noexcept { return coords_.end(); }
  [[nodiscard]] constexpr auto end() const noexcept { return coords_.end(); }

  [[nodiscard]] constexpr size_t size() const noexcept { return D; }

  [[nodiscard]] std::span<const T, D> as_span() const noexcept { return std::span<const T, D>{coords_}; }
  [[nodiscard]] std::span<T, D> as_span() noexcept { return std::span<T, D>{coords_}; }

  constexpr Point& operator+=(const Point& other) noexcept {
    for (size_t i = 0; i < D; ++i) coords_[i] += other.coords_[i];
    return *this;
  }

  constexpr Point& operator-=(const Point& other) noexcept {
    for (size_t i = 0; i < D; ++i) coords_[i] -= other.coords_[i];
    return *this;
  }

  constexpr Point& operator*=(T scalar) noexcept {
    for (auto& c : coords_) c *= scalar;
    return *this;
  }

  constexpr Point& operator/=(T scalar) noexcept {
    for (auto& c : coords_) c /= scalar;
    return *this;
  }

  [[nodiscard]] constexpr Point operator+(const Point& other) const noexcept {
    Point result = *this;
    result += other;
    return result;
  }

  [[nodiscard]] constexpr Point operator-(const Point& other) const noexcept {
    Point result = *this;
    result -= other;
    return result;
  }

  [[nodiscard]] constexpr Point operator-() const noexcept {
    Point result;
    for (size_t i = 0; i < D; ++i) result.coords_[i] = -coords_[i];
    return result;
  }

  [[nodiscard]] constexpr Point operator*(T scalar) const noexcept {
    Point result = *this;
    result *= scalar;
    return result;
  }

  [[nodiscard]] constexpr Point operator/(T scalar) const noexcept {
    Point result = *this;
    result /= scalar;
    return result;
  }

  friend constexpr Point operator*(T scalar, const Point& p) noexcept {
    return p * scalar;
  }

  [[nodiscard]] constexpr auto operator<=>(const Point&) const = default;

  [[nodiscard]] constexpr bool operator==(const Point&) const = default;

  [[nodiscard]] constexpr T dot(const Point& other) const noexcept {
    return std::inner_product(coords_.begin(), coords_.end(),
                              other.coords_.begin(), T{0});
  }

  [[nodiscard]] constexpr T squared_norm() const noexcept {
    return dot(*this);
  }

  [[nodiscard]] constexpr auto norm() const noexcept
    -> std::conditional_t<floating_point<T>, T, double> {
    using result_t = std::conditional_t<floating_point<T>, T, double>;
    return static_cast<result_t>(std::sqrt(static_cast<double>(squared_norm())));
  }

  [[nodiscard]] constexpr T squared_distance(const Point& other) const noexcept {
    return (*this - other).squared_norm();
  }

  [[nodiscard]] constexpr auto distance(const Point& other) const noexcept {
    return (*this - other).norm();
  }

  template <scalar U>
  [[nodiscard]] constexpr explicit operator Point<U, D>() const noexcept {
    Point<U, D> result;
    for (size_t i = 0; i < D; ++i)
      result[i] = static_cast<U>(coords_[i]);
    return result;
  }
};

template <scalar T>
using Point2 = Point<T, 2>;

template <scalar T>
using Point3 = Point<T, 3>;

template <scalar T>
using Point4 = Point<T, 4>;

using Point2f = Point2<float>;
using Point2d = Point2<double>;
using Point2i = Point2<int>;
using Point3f = Point3<float>;
using Point3d = Point3<double>;
using Point3i = Point3<int>;

template <scalar T, size_t D>
  requires(D >= 2)
[[nodiscard]] constexpr T cross(const Point<T, D>& a, const Point<T, D>& b) noexcept
  requires(D == 2)
{
  return a.x() * b.y() - a.y() * b.x();
}

template <scalar T>
[[nodiscard]] constexpr Point<T, 3> cross(const Point<T, 3>& a, const Point<T, 3>& b) noexcept {
  return Point<T, 3>{
      a.y() * b.z() - a.z() * b.y(),
      a.z() * b.x() - a.x() * b.z(),
      a.x() * b.y() - a.y() * b.x()};
}

template <scalar T, size_t D>
[[nodiscard]] constexpr auto orientation(const Point<T, D>& a, const Point<T, D>& b, const Point<T, D>& c) noexcept
  requires(D == 2)
{
  return cross(b - a, c - a);
}

template <scalar T, size_t D>
[[nodiscard]] constexpr auto orientation(const Point<T, D>& a, const Point<T, D>& b,
                                          const Point<T, D>& c, const Point<T, D>& d) noexcept
  requires(D == 3)
{
  return cross(b - a, c - a).dot(d - a);
}

template <scalar T, size_t D>
[[nodiscard]] constexpr T squared_distance(const Point<T, D>& a, const Point<T, D>& b) noexcept {
  return a.squared_distance(b);
}

template <scalar T, size_t D>
[[nodiscard]] constexpr auto distance(const Point<T, D>& a, const Point<T, D>& b) noexcept {
  return a.distance(b);
}

} // namespace geom

template <geom::scalar T, size_t D>
struct std::formatter<geom::Point<T, D>> : std::formatter<std::string> {
  auto format(const geom::Point<T, D>& p, auto& ctx) const {
    std::string s = "(";
    for (size_t i = 0; i < D; ++i) {
      if (i > 0) s += ", ";
      s += std::format("{}", p[i]);
    }
    s += ")";
    return std::formatter<std::string>::format(s, ctx);
  }
};

template <geom::scalar T, size_t D>
struct std::hash<geom::Point<T, D>> {
  size_t operator()(const geom::Point<T, D>& p) const noexcept {
    size_t h = 0;
    for (size_t i = 0; i < D; ++i) {
      h ^= std::hash<T>{}(p[i]) + 0x9e3779b9 + (h << 6) + (h >> 2);
    }
    return h;
  }
};
