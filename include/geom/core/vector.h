#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <array>
#include <compare>
#include <concepts>
#include <format>
#include <functional>
#include <numeric>

namespace geom {

template <scalar T, size_t D>
  requires(D >= 2)
class Vector {
  std::array<T, D> comp_;

public:
  using value_type = T;
  static constexpr size_t dimension = D;

  constexpr Vector() noexcept
    requires(D > 0)
      : comp_{} {
  }

  constexpr Vector(std::initializer_list<T> list) {
    if (list.size() != D)
      throw std::invalid_argument("Wrong number of components");
    std::ranges::copy(list, comp_.begin());
  }

  template <typename... Args>
    requires(sizeof...(Args) == D && (std::convertible_to<Args, T> && ...))
  explicit constexpr Vector(Args... args) noexcept
      : comp_{static_cast<T>(args)...} {
  }

  explicit constexpr Vector(const Point<T, D>& from, const Point<T, D>& to) noexcept {
    for (size_t i = 0; i < D; ++i)
      comp_[i] = to[i] - from[i];
  }

  explicit constexpr Vector(const Point<T, D>& p) noexcept {
    for (size_t i = 0; i < D; ++i)
      comp_[i] = p[i];
  }

  [[nodiscard]] static constexpr Vector zero() noexcept { return Vector{}; }

  [[nodiscard]] static constexpr Vector unit_x() noexcept {
    Vector v;
    v.comp_[0] = T{1};
    return v;
  }

  [[nodiscard]] static constexpr Vector unit_y() noexcept
    requires(D >= 2)
  {
    Vector v;
    v.comp_[1] = T{1};
    return v;
  }

  [[nodiscard]] static constexpr Vector unit_z() noexcept
    requires(D >= 3)
  {
    Vector v;
    v.comp_[2] = T{1};
    return v;
  }

  [[nodiscard]] constexpr const T& x() const noexcept { return comp_[0]; }
  [[nodiscard]] constexpr T& x() noexcept { return comp_[0]; }
  [[nodiscard]] constexpr const T& y() const noexcept
    requires(D >= 2)
  { return comp_[1]; }
  [[nodiscard]] constexpr T& y() noexcept
    requires(D >= 2)
  { return comp_[1]; }
  [[nodiscard]] constexpr const T& z() const noexcept
    requires(D >= 3)
  { return comp_[2]; }
  [[nodiscard]] constexpr T& z() noexcept
    requires(D >= 3)
  { return comp_[2]; }

  [[nodiscard]] constexpr const T& operator[](size_t i) const noexcept { return comp_[i]; }
  [[nodiscard]] constexpr T& operator[](size_t i) noexcept { return comp_[i]; }

  [[nodiscard]] constexpr auto begin() noexcept { return comp_.begin(); }
  [[nodiscard]] constexpr auto begin() const noexcept { return comp_.begin(); }
  [[nodiscard]] constexpr auto end() noexcept { return comp_.end(); }
  [[nodiscard]] constexpr auto end() const noexcept { return comp_.end(); }

  [[nodiscard]] constexpr size_t size() const noexcept { return D; }

  Vector& operator+=(const Vector& other) noexcept {
    for (size_t i = 0; i < D; ++i) comp_[i] += other.comp_[i];
    return *this;
  }

  Vector& operator-=(const Vector& other) noexcept {
    for (size_t i = 0; i < D; ++i) comp_[i] -= other.comp_[i];
    return *this;
  }

  Vector& operator*=(T scalar) noexcept {
    for (auto& c : comp_) c *= scalar;
    return *this;
  }

  Vector& operator/=(T scalar) noexcept {
    for (auto& c : comp_) c /= scalar;
    return *this;
  }

  [[nodiscard]] constexpr Vector operator+(const Vector& other) const noexcept {
    Vector r = *this; r += other; return r;
  }
  [[nodiscard]] constexpr Vector operator-(const Vector& other) const noexcept {
    Vector r = *this; r -= other; return r;
  }
  [[nodiscard]] constexpr Vector operator-() const noexcept {
    Vector r;
    for (size_t i = 0; i < D; ++i) r.comp_[i] = -comp_[i];
    return r;
  }
  [[nodiscard]] constexpr Vector operator*(T scalar) const noexcept {
    Vector r = *this; r *= scalar; return r;
  }
  [[nodiscard]] constexpr Vector operator/(T scalar) const noexcept {
    Vector r = *this; r /= scalar; return r;
  }

  friend constexpr Vector operator*(T scalar, const Vector& v) noexcept {
    return v * scalar;
  }

  [[nodiscard]] constexpr auto operator<=>(const Vector&) const = default;
  [[nodiscard]] constexpr bool operator==(const Vector&) const = default;

  [[nodiscard]] constexpr T dot(const Vector& other) const noexcept {
    return std::inner_product(comp_.begin(), comp_.end(), other.comp_.begin(), T{0});
  }

  [[nodiscard]] constexpr T squared_norm() const noexcept { return dot(*this); }

  [[nodiscard]] constexpr auto norm() const noexcept
    -> std::conditional_t<floating_point<T>, T, double> {
    using result_t = std::conditional_t<floating_point<T>, T, double>;
    return static_cast<result_t>(std::sqrt(static_cast<double>(squared_norm())));
  }

  [[nodiscard]] constexpr Vector normalized() const noexcept
    requires floating_point<T>
  {
    T n = norm();
    if (approx_zero(n)) return *this;
    return *this / n;
  }

  [[nodiscard]] constexpr Vector project_onto(const Vector& onto) const noexcept {
    T dot_onto = onto.dot(onto);
    if (approx_zero(dot_onto)) return Vector::zero();
    return onto * (dot(onto) / dot_onto);
  }

  [[nodiscard]] constexpr Point<T, D> to_point() const noexcept {
    Point<T, D> p;
    for (size_t i = 0; i < D; ++i) p[i] = comp_[i];
    return p;
  }
};

template <scalar T>
using Vector2 = Vector<T, 2>;

template <scalar T>
using Vector3 = Vector<T, 3>;

using Vector2f = Vector2<float>;
using Vector2d = Vector2<double>;
using Vector3f = Vector3<float>;
using Vector3d = Vector3<double>;

template <scalar T>
[[nodiscard]] constexpr T cross(const Vector<T, 2>& a, const Vector<T, 2>& b) noexcept {
  return a.x() * b.y() - a.y() * b.x();
}

template <scalar T>
[[nodiscard]] constexpr Vector<T, 3> cross(const Vector<T, 3>& a, const Vector<T, 3>& b) noexcept {
  return Vector<T, 3>{
      a.y() * b.z() - a.z() * b.y(),
      a.z() * b.x() - a.x() * b.z(),
      a.x() * b.y() - a.y() * b.x()};
}

template <scalar T, size_t D>
[[nodiscard]] constexpr T triple_product(const Vector<T, D>& a,
                                          const Vector<T, D>& b,
                                          const Vector<T, D>& c) noexcept
  requires(D >= 3)
{
  return a.dot(cross(b, c));
}

} // namespace geom

template <geom::scalar T, size_t D>
struct std::formatter<geom::Vector<T, D>> : std::formatter<std::string> {
  auto format(const geom::Vector<T, D>& v, auto& ctx) const {
    std::string s = "<";
    for (size_t i = 0; i < D; ++i) {
      if (i > 0) s += ", ";
      s += std::format("{}", v[i]);
    }
    s += ">";
    return std::formatter<std::string>::format(s, ctx);
  }
};
