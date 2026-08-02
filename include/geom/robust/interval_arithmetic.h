#pragma once

#include <geom/core/concepts.h>
#include <algorithm>
#include <array>
#include <optional>
#include <cmath>
#include <concepts>
#include <limits>
#include <numeric>
#include <ranges>
#include <stdexcept>

namespace geom {
namespace robust {

template <scalar T>
class Interval {
  T lo_;
  T hi_;

public:
  using value_type = T;

  constexpr Interval() noexcept
    requires std::default_initializable<T>
    : lo_{}, hi_{} {}

  constexpr Interval(T lo, T hi) noexcept
    : lo_(lo), hi_(hi) {}

  constexpr explicit Interval(T val) noexcept
    : lo_(val), hi_(val) {}

  [[nodiscard]] constexpr T lo() const noexcept { return lo_; }
  [[nodiscard]] constexpr T hi() const noexcept { return hi_; }
  [[nodiscard]] constexpr T lower() const noexcept { return lo_; }
  [[nodiscard]] constexpr T upper() const noexcept { return hi_; }

  [[nodiscard]] constexpr T width() const noexcept { return hi_ - lo_; }
  [[nodiscard]] constexpr T midpoint() const noexcept { return (lo_ + hi_) / T{2}; }
  [[nodiscard]] constexpr T radius() const noexcept { return width() / T{2}; }

  [[nodiscard]] constexpr bool contains(T val) const noexcept {
    return lo_ <= val && val <= hi_;
  }

  [[nodiscard]] constexpr bool contains(const Interval& other) const noexcept {
    return lo_ <= other.lo_ && other.hi_ <= hi_;
  }

  [[nodiscard]] constexpr bool overlaps(const Interval& other) const noexcept {
    return hi_ >= other.lo_ && lo_ <= other.hi_;
  }

  [[nodiscard]] constexpr bool is_strictly_positive() const noexcept {
    return lo_ > T{0};
  }

  [[nodiscard]] constexpr bool is_strictly_negative() const noexcept {
    return hi_ < T{0};
  }

  [[nodiscard]] constexpr bool contains_zero() const noexcept {
    return lo_ <= T{0} && T{0} <= hi_;
  }

  [[nodiscard]] constexpr bool is_singleton() const noexcept {
    return lo_ == hi_;
  }

  // Arithmetic with outward rounding
  [[nodiscard]] constexpr Interval operator+(const Interval& other) const noexcept {
    if constexpr (floating_point<T>) {
      T lo = std::nextafter(lo_ + other.lo_, -std::numeric_limits<T>::infinity());
      T hi = std::nextafter(hi_ + other.hi_, std::numeric_limits<T>::infinity());
      return {lo, hi};
    } else {
      return {lo_ + other.lo_, hi_ + other.hi_};
    }
  }

  [[nodiscard]] constexpr Interval operator-(const Interval& other) const noexcept {
    if constexpr (floating_point<T>) {
      T lo = std::nextafter(lo_ - other.hi_, -std::numeric_limits<T>::infinity());
      T hi = std::nextafter(hi_ - other.lo_, std::numeric_limits<T>::infinity());
      return {lo, hi};
    } else {
      return {lo_ - other.hi_, hi_ - other.lo_};
    }
  }

  [[nodiscard]] constexpr Interval operator*(const Interval& other) const noexcept {
    if constexpr (floating_point<T>) {
      std::array<T, 4> prods = {
          lo_ * other.lo_, lo_ * other.hi_,
          hi_ * other.lo_, hi_ * other.hi_};
      auto [min, max] = std::ranges::minmax_element(prods);
      T lo = std::nextafter(*min, -std::numeric_limits<T>::infinity());
      T hi = std::nextafter(*max, std::numeric_limits<T>::infinity());
      return {lo, hi};
    } else {
      auto [min, max] = std::minmax({lo_ * other.lo_, lo_ * other.hi_,
                                      hi_ * other.lo_, hi_ * other.hi_});
      return {min, max};
    }
  }

  [[nodiscard]] constexpr Interval operator/(const Interval& other) const {
    if (other.contains_zero())
      throw std::domain_error("Interval division by interval containing zero");
    if constexpr (floating_point<T>) {
      std::array<T, 4> quotients = {
          lo_ / other.lo_, lo_ / other.hi_,
          hi_ / other.lo_, hi_ / other.hi_};
      auto [min, max] = std::ranges::minmax_element(quotients);
      T lo = std::nextafter(*min, -std::numeric_limits<T>::infinity());
      T hi = std::nextafter(*max, std::numeric_limits<T>::infinity());
      return {lo, hi};
    } else {
      auto d = static_cast<double>(other.lo_);
      auto e = static_cast<double>(other.hi_);
      std::array<double, 4> quotients = {
          static_cast<double>(lo_) / d, static_cast<double>(lo_) / e,
          static_cast<double>(hi_) / d, static_cast<double>(hi_) / e};
      auto [min, max] = std::ranges::minmax_element(quotients);
      return {static_cast<T>(std::floor(*min)), static_cast<T>(std::ceil(*max))};
    }
  }

  [[nodiscard]] constexpr Interval operator-() const noexcept {
    return {-hi_, -lo_};
  }

  constexpr Interval& operator+=(const Interval& other) noexcept {
    *this = *this + other;
    return *this;
  }

  constexpr Interval& operator-=(const Interval& other) noexcept {
    *this = *this - other;
    return *this;
  }

  constexpr Interval& operator*=(const Interval& other) noexcept {
    *this = *this * other;
    return *this;
  }

  constexpr Interval& operator/=(const Interval& other) {
    *this = *this / other;
    return *this;
  }

  // Arithmetic with scalars
  [[nodiscard]] friend constexpr Interval operator+(T s, const Interval& iv) noexcept {
    return Interval(s) + iv;
  }

  [[nodiscard]] friend constexpr Interval operator-(T s, const Interval& iv) noexcept {
    return Interval(s) - iv;
  }

  [[nodiscard]] friend constexpr Interval operator*(T s, const Interval& iv) noexcept {
    return Interval(s) * iv;
  }

  [[nodiscard]] friend constexpr Interval operator/(T s, const Interval& iv) {
    return Interval(s) / iv;
  }

  // Guaranteed comparisons
  [[nodiscard]] constexpr bool operator<(const Interval& other) const noexcept {
    return hi_ < other.lo_;
  }

  [[nodiscard]] constexpr bool operator>(const Interval& other) const noexcept {
    return lo_ > other.hi_;
  }

  [[nodiscard]] constexpr bool operator<=(const Interval& other) const noexcept {
    return hi_ <= other.lo_;
  }

  [[nodiscard]] constexpr bool operator>=(const Interval& other) const noexcept {
    return lo_ >= other.hi_;
  }

  [[nodiscard]] constexpr bool operator==(const Interval& other) const noexcept {
    return overlaps(other);
  }

  [[nodiscard]] constexpr bool operator!=(const Interval& other) const noexcept {
    return !overlaps(other);
  }

  // Possibly/certainly comparisons (informative names)
  [[nodiscard]] constexpr bool certainly_less(const Interval& other) const noexcept {
    return hi_ < other.lo_;
  }

  [[nodiscard]] constexpr bool certainly_greater(const Interval& other) const noexcept {
    return lo_ > other.hi_;
  }

  [[nodiscard]] constexpr bool possibly_less(const Interval& other) const noexcept {
    return lo_ < other.hi_;
  }

  [[nodiscard]] constexpr bool possibly_greater(const Interval& other) const noexcept {
    return hi_ > other.lo_;
  }

  // Unchecked: the best guess (midpoint-based)
  [[nodiscard]] constexpr int sign() const noexcept {
    if (is_strictly_positive()) return 1;
    if (is_strictly_negative()) return -1;
    return 0;
  }

  // Interval intersection
  [[nodiscard]] constexpr std::optional<Interval> intersect(const Interval& other) const noexcept {
    T l = std::max(lo_, other.lo_);
    T h = std::min(hi_, other.hi_);
    if (l > h) return std::nullopt;
    return Interval{l, h};
  }

  // Interval hull
  [[nodiscard]] constexpr Interval hull(const Interval& other) const noexcept {
    return {std::min(lo_, other.lo_), std::max(hi_, other.hi_)};
  }
};

template <typename T>
concept interval_like = requires(const T& iv) {
  { iv.lo() } -> scalar;
  { iv.hi() } -> scalar;
  { iv.width() } -> scalar;
  { iv.contains_zero() } -> std::convertible_to<bool>;
  { iv.sign() } -> std::convertible_to<int>;
};

} // namespace robust
} // namespace geom
