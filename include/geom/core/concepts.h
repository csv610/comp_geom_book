#pragma once

#include <cmath>
#include <concepts>
#include <type_traits>
#include <numbers>

namespace geom {

template <typename T>
concept arithmetic = std::is_arithmetic_v<T>;

template <typename T>
concept floating_point = std::is_floating_point_v<T>;

template <typename T>
concept integer = std::is_integral_v<T> && !std::is_same_v<T, bool>;

template <typename T>
concept scalar = floating_point<T> || integer<T>;

template <typename S>
concept point_like = requires(const S& p) {
  { p.x() } -> scalar;
  { p.y() } -> scalar;
};

template <typename S>
concept point_3d_like = point_like<S> && requires(const S& p) {
  { p.z() } -> scalar;
};

template <typename V>
concept vector_like = requires(const V& v) {
  { v.x() } -> scalar;
  { v.y() } -> scalar;
  { v.norm() } -> floating_point;
};

template <typename L>
concept line_like = requires(const L& l) {
  { l.a() } -> point_like;
  { l.b() } -> point_like;
  { l.direction() } -> vector_like;
};

template <typename T>
concept geometric_object = requires(const T& obj) {
  requires std::copy_constructible<T>;
  requires std::equality_comparable<T>;
};

template <scalar T>
constexpr T epsilon = T(1e-10);

template <floating_point T>
constexpr bool approx_equal(T a, T b, T eps = epsilon<T>) noexcept {
  if constexpr (std::is_floating_point_v<T>) {
    return std::abs(a - b) <= eps;
  } else {
    return a == b;
  }
}

template <floating_point T>
constexpr bool approx_zero(T a, T eps = epsilon<T>) noexcept {
  return std::abs(a) <= eps;
}

} // namespace geom
