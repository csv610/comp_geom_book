#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/line.h>
#include <optional>
#include <algorithm>

namespace geom {

template <scalar T, size_t D>
  requires(D >= 2)
class Segment {
  Point<T, D> a_;
  Point<T, D> b_;

public:
  using value_type = T;
  static constexpr size_t dimension = D;

  constexpr Segment() noexcept : a_{}, b_{} {}
  constexpr Segment(const Point<T, D>& a, const Point<T, D>& b) noexcept
      : a_(a), b_(b) {}

  [[nodiscard]] constexpr const Point<T, D>& a() const noexcept { return a_; }
  [[nodiscard]] constexpr const Point<T, D>& b() const noexcept { return b_; }

  [[nodiscard]] constexpr Vector<T, D> direction() const noexcept {
    return Vector<T, D>(a_, b_);
  }

  [[nodiscard]] constexpr T length() const noexcept { return a_.distance(b_); }
  [[nodiscard]] constexpr T squared_length() const noexcept { return a_.squared_distance(b_); }

  [[nodiscard]] constexpr Point<T, D> midpoint() const noexcept {
    return Point<T, D>((a_ + b_) / T{2});
  }

  [[nodiscard]] constexpr Point<T, D> point_at(T t) const noexcept {
    return a_ + (b_ - a_) * t;
  }

  [[nodiscard]] constexpr Line<T, D> supporting_line() const noexcept {
    return Line<T, D>(a_, b_);
  }

  [[nodiscard]] constexpr bool contains(const Point<T, D>& p, T eps = epsilon<T>) const noexcept {
    auto d = direction();
    auto pa = Vector<T, D>(a_, p);
    auto pb = Vector<T, D>(p, b_);
    if constexpr (D == 2) {
      if (!approx_zero(cross(d, pa), eps)) return false;
    } else {
      auto dd = cross(d, pa);
      if (!approx_zero(dd.squared_norm(), eps)) return false;
    }
    T dot_pa = d.dot(pa);
    return dot_pa >= -eps && dot_pa <= d.squared_norm() + eps;
  }

  [[nodiscard]] constexpr std::optional<Point<T, D>> intersect(const Segment& other) const noexcept
    requires(D == 2)
  {
    auto d1 = direction();
    auto d2 = other.direction();
    auto diff = other.a_ - a_;
    T denom = cross(d1, d2);
    if (approx_zero(denom)) return std::nullopt;
    auto cast_d2 = d2.to_point();
    auto cast_d1 = d1.to_point();
    T t1 = cross(diff, cast_d2) / denom;
    T t2 = cross(diff, cast_d1) / denom;
    if (t1 < -epsilon<T> || t1 > T{1} + epsilon<T> ||
        t2 < -epsilon<T> || t2 > T{1} + epsilon<T>)
      return std::nullopt;
    return point_at(std::clamp(t1, T{0}, T{1}));
  }

  [[nodiscard]] constexpr T distance(const Point<T, D>& p) const noexcept {
    auto d = direction();
    auto pa = Vector<T, D>(a_, p);
    T t = d.dot(pa) / d.squared_norm();
    t = std::clamp(t, T{0}, T{1});
    return p.distance(point_at(t));
  }

  [[nodiscard]] constexpr T squared_distance(const Point<T, D>& p) const noexcept {
    auto d = direction();
    auto pa = Vector<T, D>(a_, p);
    T t = d.dot(pa) / d.squared_norm();
    t = std::clamp(t, T{0}, T{1});
    return p.squared_distance(point_at(t));
  }

  [[nodiscard]] constexpr T distance(const Segment& other) const noexcept
    requires(D == 2)
  {
    auto d1 = direction();
    auto d2 = other.direction();
    auto diff = other.a_ - a_;
    T denom = cross(d1, d2);
    if (!approx_zero(denom)) {
      T t1 = cross(diff, d2.to_point()) / denom;
      T t2 = cross(diff, d1.to_point()) / denom;
      if (t1 >= T{0} && t1 <= T{1} && t2 >= T{0} && t2 <= T{1})
        return T{0};
    }
    return std::min({distance(other.a_), distance(other.b_),
                     other.distance(a_), other.distance(b_)});
  }

  [[nodiscard]] constexpr auto operator<=>(const Segment&) const = default;
  [[nodiscard]] constexpr bool operator==(const Segment&) const = default;
};

template <scalar T>
using Segment2 = Segment<T, 2>;

template <scalar T>
using Segment3 = Segment<T, 3>;

using Segment2f = Segment2<float>;
using Segment2d = Segment2<double>;
using Segment3f = Segment3<float>;
using Segment3d = Segment3<double>;

} // namespace geom
