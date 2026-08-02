#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <algorithm>
#include <limits>
#include <optional>

namespace geom {

template <scalar T, size_t D>
  requires(D >= 2)
class BBox {
  Point<T, D> min_;
  Point<T, D> max_;

public:
  using value_type = T;
  static constexpr size_t dimension = D;

  constexpr BBox() noexcept
      : min_(Point<T, D>(std::numeric_limits<T>::max())),
        max_(Point<T, D>(std::numeric_limits<T>::lowest())) {}

  constexpr BBox(const Point<T, D>& min, const Point<T, D>& max) noexcept
      : min_(min), max_(max) {}

  constexpr explicit BBox(const Point<T, D>& p) noexcept
      : min_(p), max_(p) {}

  template <std::ranges::input_range R>
    requires std::same_as<std::ranges::range_value_t<R>, Point<T, D>>
  constexpr explicit BBox(R&& points) noexcept
      : BBox() {
    for (const auto& p : points)
      extend(p);
  }

  [[nodiscard]] constexpr const Point<T, D>& min() const noexcept { return min_; }
  [[nodiscard]] constexpr const Point<T, D>& max() const noexcept { return max_; }

  [[nodiscard]] constexpr Vector<T, D> extent() const noexcept {
    return Vector<T, D>(min_, max_);
  }

  [[nodiscard]] constexpr Point<T, D> center() const noexcept {
    return (min_ + max_) / T{2};
  }

  [[nodiscard]] constexpr T volume() const noexcept {
    T vol = T{1};
    for (size_t i = 0; i < D; ++i)
      vol *= (max_[i] - min_[i]);
    return vol;
  }

  [[nodiscard]] constexpr T surface_area() const noexcept
    requires(D == 3)
  {
    auto e = extent();
    return T{2} * (e.x() * e.y() + e.x() * e.z() + e.y() * e.z());
  }

  [[nodiscard]] constexpr T area() const noexcept
    requires(D == 2)
  {
    auto e = extent();
    return e.x() * e.y();
  }

  constexpr void extend(const Point<T, D>& p) noexcept {
    for (size_t i = 0; i < D; ++i) {
      min_[i] = std::min(min_[i], p[i]);
      max_[i] = std::max(max_[i], p[i]);
    }
  }

  constexpr void extend(const BBox& other) noexcept {
    extend(other.min_);
    extend(other.max_);
  }

  [[nodiscard]] constexpr bool contains(const Point<T, D>& p) const noexcept {
    for (size_t i = 0; i < D; ++i)
      if (p[i] < min_[i] || p[i] > max_[i]) return false;
    return true;
  }

  [[nodiscard]] constexpr bool intersects(const BBox& other) const noexcept {
    for (size_t i = 0; i < D; ++i)
      if (max_[i] < other.min_[i] || min_[i] > other.max_[i]) return false;
    return true;
  }

  [[nodiscard]] constexpr std::optional<BBox> intersect(const BBox& other) const noexcept {
    BBox result;
    for (size_t i = 0; i < D; ++i) {
      result.min_[i] = std::max(min_[i], other.min_[i]);
      result.max_[i] = std::min(max_[i], other.max_[i]);
      if (result.min_[i] > result.max_[i]) return std::nullopt;
    }
    return result;
  }

  [[nodiscard]] constexpr T squared_distance(const Point<T, D>& p) const noexcept {
    T dist_sq = T{0};
    for (size_t i = 0; i < D; ++i) {
      if (p[i] < min_[i]) {
        T diff = min_[i] - p[i];
        dist_sq += diff * diff;
      } else if (p[i] > max_[i]) {
        T diff = p[i] - max_[i];
        dist_sq += diff * diff;
      }
    }
    return dist_sq;
  }

  [[nodiscard]] constexpr bool empty() const noexcept {
    for (size_t i = 0; i < D; ++i)
      if (min_[i] > max_[i]) return true;
    return false;
  }

  [[nodiscard]] constexpr Point<T, D> corner(int index) const noexcept {
    Point<T, D> p;
    for (size_t i = 0; i < D; ++i)
      p[i] = (index & (1 << i)) ? max_[i] : min_[i];
    return p;
  }

  [[nodiscard]] constexpr Point<T, D> clamp(const Point<T, D>& p) const noexcept {
    Point<T, D> result;
    for (size_t i = 0; i < D; ++i)
      result[i] = std::clamp(p[i], min_[i], max_[i]);
    return result;
  }

  [[nodiscard]] constexpr auto operator<=>(const BBox&) const = default;
  [[nodiscard]] constexpr bool operator==(const BBox&) const = default;
};

template <scalar T>
using BBox2 = BBox<T, 2>;

template <scalar T>
using BBox3 = BBox<T, 3>;

using BBox2f = BBox2<float>;
using BBox2d = BBox2<double>;
using BBox3f = BBox3<float>;
using BBox3d = BBox3<double>;

} // namespace geom
