#pragma once

#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/core/bbox.h>
#include <vector>
#include <algorithm>
#include <ranges>

namespace geom {

template <scalar T>
class Polygon {
  std::vector<Point<T, 2>> vertices_;

public:
  using value_type = T;

  Polygon() = default;

  explicit Polygon(std::vector<Point<T, 2>> vertices) noexcept
      : vertices_(std::move(vertices)) {}

  template <std::ranges::input_range R>
    requires std::same_as<std::ranges::range_value_t<R>, Point<T, 2>>
  explicit Polygon(R&& range) noexcept
      : vertices_(std::ranges::begin(range), std::ranges::end(range)) {}

  [[nodiscard]] constexpr const auto& vertices() const noexcept { return vertices_; }

  [[nodiscard]] constexpr size_t size() const noexcept { return vertices_.size(); }

  [[nodiscard]] constexpr const Point<T, 2>& operator[](size_t i) const noexcept {
    return vertices_[i];
  }

  [[nodiscard]] constexpr Segment<T, 2> edge(size_t i) const noexcept {
    return Segment<T, 2>(vertices_[i], vertices_[(i + 1) % vertices_.size()]);
  }

  [[nodiscard]] constexpr T signed_area() const noexcept {
    T area = T{0};
    for (size_t i = 0; i < vertices_.size(); ++i) {
      const auto& a = vertices_[i];
      const auto& b = vertices_[(i + 1) % vertices_.size()];
      area += cross(a, b);
    }
    return area / T{2};
  }

  [[nodiscard]] constexpr T area() const noexcept { return std::abs(signed_area()); }

  [[nodiscard]] constexpr bool is_ccw() const noexcept { return signed_area() > T{0}; }

  constexpr void reverse() noexcept {
    std::ranges::reverse(vertices_);
  }

  constexpr void ensure_ccw() noexcept {
    if (!is_ccw()) reverse();
  }

  [[nodiscard]] constexpr bool is_simple() const noexcept {
    if (vertices_.size() < 3) return false;
    for (size_t i = 0; i < vertices_.size(); ++i) {
      for (size_t j = i + 2; j < vertices_.size(); ++j) {
        if ((j + 1) % vertices_.size() == i) continue;
        if ((i + 1) % vertices_.size() == j) continue;
        if (edge(i).intersect(edge(j))) return false;
      }
    }
    return true;
  }

  [[nodiscard]] constexpr BBox<T, 2> bbox() const noexcept {
    return BBox<T, 2>(vertices_);
  }

  [[nodiscard]] constexpr Point<T, 2> centroid() const noexcept {
    Point<T, 2> c{};
    for (const auto& v : vertices_)
      c = c + v;
    return c / static_cast<T>(vertices_.size());
  }

  [[nodiscard]] constexpr T perimeter() const noexcept {
    T p = T{0};
    for (size_t i = 0; i < vertices_.size(); ++i)
      p += edge(i).length();
    return p;
  }

  [[nodiscard]] constexpr bool contains(const Point<T, 2>& p) const noexcept {
    bool inside = false;
    for (size_t i = 0, j = vertices_.size() - 1; i < vertices_.size(); j = i++) {
      const auto& vi = vertices_[i];
      const auto& vj = vertices_[j];
      if ((vi.y() > p.y()) != (vj.y() > p.y()) &&
          p.x() < (vj.x() - vi.x()) * (p.y() - vi.y()) / (vj.y() - vi.y()) + vi.x())
        inside = !inside;
    }
    return inside;
  }

  [[nodiscard]] constexpr bool is_convex() const noexcept {
    if (vertices_.size() < 3) return false;
    bool positive = false;
    bool negative = false;
    for (size_t i = 0; i < vertices_.size(); ++i) {
      const auto& a = vertices_[i];
      const auto& b = vertices_[(i + 1) % vertices_.size()];
      const auto& c = vertices_[(i + 2) % vertices_.size()];
      T o = orientation(a, b, c);
      if (o > T{0}) positive = true;
      if (o < T{0}) negative = true;
      if (positive && negative) return false;
    }
    return true;
  }

  auto operator<=>(const Polygon&) const = default;
  bool operator==(const Polygon&) const = default;
};

template <scalar T>
using Polygon2 = Polygon<T>;

using Polygon2f = Polygon<float>;
using Polygon2d = Polygon<double>;
using Polygon2i = Polygon<int>;

} // namespace geom
