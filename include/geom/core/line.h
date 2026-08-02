#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <optional>

namespace geom {

template <scalar T, size_t D>
  requires(D >= 2)
class Line {
  Point<T, D> a_;
  Point<T, D> b_;

public:
  using value_type = T;
  static constexpr size_t dimension = D;

  constexpr Line() noexcept : a_{}, b_{} {}

  constexpr Line(const Point<T, D>& a, const Point<T, D>& b) noexcept
      : a_(a), b_(b) {}

  [[nodiscard]] constexpr const Point<T, D>& a() const noexcept { return a_; }
  [[nodiscard]] constexpr const Point<T, D>& b() const noexcept { return b_; }

  [[nodiscard]] constexpr Vector<T, D> direction() const noexcept {
    return Vector<T, D>(a_, b_);
  }

  [[nodiscard]] constexpr Point<T, D> point_at(T t) const noexcept {
    return a_ + (b_ - a_) * t;
  }

  [[nodiscard]] constexpr std::optional<T> intersect_param(const Line& other) const noexcept
    requires(D == 2)
  {
    auto d1 = direction();
    auto d2 = other.direction();
    T denom = cross(d1, d2);
    if (approx_zero(denom)) return std::nullopt;
    auto diff = other.a_ - a_;
    auto d2_pt = d2.to_point();
    return cross(diff, d2_pt) / denom;
  }

  [[nodiscard]] constexpr std::optional<Point<T, D>> intersect(const Line& other) const noexcept
    requires(D == 2)
  {
    auto t = intersect_param(other);
    if (!t) return std::nullopt;
    return point_at(*t);
  }

  [[nodiscard]] constexpr T distance(const Point<T, D>& p) const noexcept {
    auto d = direction();
    auto diff = Vector<T, D>(a_, p);
    if constexpr (D == 2) {
      return std::abs(cross(d, diff)) / d.norm();
    } else {
      return cross(d, diff).norm() / d.norm();
    }
  }

  [[nodiscard]] constexpr T squared_distance(const Point<T, D>& p) const noexcept {
    auto d = direction();
    auto diff = Vector<T, D>(a_, p);
    if constexpr (D == 2) {
      T c = cross(d, diff);
      return (c * c) / d.squared_norm();
    } else {
      return cross(d, diff).squared_norm() / d.squared_norm();
    }
  }

  [[nodiscard]] constexpr Vector<T, D> normal() const noexcept
    requires(D == 2)
  {
    auto d = direction();
    return Vector<T, D>{-d.y(), d.x()}.normalized();
  }

  [[nodiscard]] constexpr auto operator<=>(const Line&) const = default;
  [[nodiscard]] constexpr bool operator==(const Line&) const = default;
};

template <scalar T>
using Line2 = Line<T, 2>;

template <scalar T>
using Line3 = Line<T, 3>;

using Line2f = Line2<float>;
using Line2d = Line2<double>;
using Line3f = Line3<float>;
using Line3d = Line3<double>;

} // namespace geom
