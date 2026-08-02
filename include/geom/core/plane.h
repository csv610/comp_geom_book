#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <optional>

namespace geom {

template <scalar T>
class Plane {
  Point<T, 3> point_;
  Vector<T, 3> normal_;

public:
  using value_type = T;

  constexpr Plane() noexcept : point_{}, normal_{T{0}, T{0}, T{1}} {}

  constexpr Plane(const Point<T, 3>& point, const Vector<T, 3>& normal) noexcept
      : point_(point), normal_(normal.normalized()) {}

  static constexpr Plane through_point(const Point<T, 3>& p,
                                        const Point<T, 3>& q,
                                        const Point<T, 3>& r) noexcept {
    auto normal = cross(Vector<T, 3>(p, q), Vector<T, 3>(p, r)).normalized();
    return Plane(p, normal);
  }

  [[nodiscard]] constexpr const Point<T, 3>& point() const noexcept { return point_; }
  [[nodiscard]] constexpr const Vector<T, 3>& normal() const noexcept { return normal_; }

  [[nodiscard]] constexpr T signed_distance(const Point<T, 3>& p) const noexcept {
    return Vector<T, 3>(point_, p).dot(normal_);
  }

  [[nodiscard]] constexpr T distance(const Point<T, 3>& p) const noexcept {
    return std::abs(signed_distance(p));
  }

  [[nodiscard]] constexpr T side_of(const Point<T, 3>& p) const noexcept {
    return signed_distance(p);
  }

  [[nodiscard]] constexpr Point<T, 3> project(const Point<T, 3>& p) const noexcept {
    return p - normal_ * signed_distance(p);
  }

  [[nodiscard]] constexpr std::optional<Line<T, 3>> intersect(const Plane& other) const noexcept {
    auto dir = cross(normal_, other.normal_);
    if (approx_zero(dir.squared_norm())) return std::nullopt;
    dir = dir.normalized();
    T a = normal_.dot(other.normal_);
    T b = normal_.dot(dir);
    T c = other.normal_.dot(dir);
    T d = -normal_.dot(Vector<T, 3>(Point<T, 3>{}, point_));
    T e = -other.normal_.dot(Vector<T, 3>(Point<T, 3>{}, other.point_));
    T denom = T{1} - a * a;
    if (approx_zero(denom)) return std::nullopt;
    T t1 = (a * e - d) / denom;
    T t2 = (a * d - e) / denom;
    auto p = Point<T, 3>{} + normal_ * t1 + dir * t2;
    return Line<T, 3>(p, p + dir);
  }

  [[nodiscard]] constexpr std::optional<Point<T, 3>> intersect(const Line<T, 3>& line) const noexcept {
    auto d = line.direction();
    T denom = normal_.dot(d);
    if (approx_zero(denom)) return std::nullopt;
    T t = -signed_distance(line.a()) / denom;
    return line.point_at(t);
  }

  [[nodiscard]] constexpr auto operator<=>(const Plane&) const = default;
  [[nodiscard]] constexpr bool operator==(const Plane&) const = default;
};

using Planef = Plane<float>;
using Planed = Plane<double>;

} // namespace geom
