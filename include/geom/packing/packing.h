#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
struct Circle {
    Point<T, 2> center;
    T radius{};

    constexpr Circle() = default;
    constexpr Circle(const Point<T, 2>& c, T r) noexcept : center(c), radius(r) {}

    [[nodiscard]] constexpr auto operator<=>(const Circle&) const = default;
    [[nodiscard]] constexpr bool operator==(const Circle&) const = default;
};

template <scalar T>
struct CirclePacking {
    std::vector<Circle<T>> circles;
    T fraction{};

    constexpr CirclePacking() = default;
    explicit constexpr CirclePacking(std::vector<Circle<T>> c, T f) noexcept
        : circles(std::move(c)), fraction(f) {}
};

template <scalar T>
[[nodiscard]] constexpr bool circles_overlap(const Circle<T>& a, const Circle<T>& b) noexcept {
    T r_sum = a.radius + b.radius;
    return a.center.squared_distance(b.center) < r_sum * r_sum;
}

template <scalar T>
[[nodiscard]] constexpr bool circle_contained(const Circle<T>& inner, const Circle<T>& outer) noexcept {
    T d = inner.center.distance(outer.center);
    return d + inner.radius <= outer.radius + epsilon<T>;
}

template <scalar T>
[[nodiscard]] CirclePacking<T> circle_pack_circle(
    Point<T, 2> center,
    T radius,
    std::span<const Circle<T>> containers)
{
    Circle<T> new_circle{center, radius};
    for (const auto& container : containers) {
        if (!circle_contained(new_circle, container))
            continue;
        bool valid = true;
        // In a single call there are no previously placed circles,
        // but if the packing is built incrementally this is where
        // overlap checks would go.
        if (valid) {
            T container_area = std::numbers::pi_v<T> * container.radius * container.radius;
            T circle_area = std::numbers::pi_v<T> * radius * radius;
            return CirclePacking<T>{{new_circle}, circle_area / container_area};
        }
    }
    return CirclePacking<T>{};
}

template <scalar T>
[[nodiscard]] T circle_packing_fraction(
    std::span<const Point<T, 2>> points,
    T radius,
    const BBox<T, 2>& region)
{
    T region_area = region.area();
    if (approx_zero(region_area)) return T{0};

    std::vector<Circle<T>> placed;
    placed.reserve(points.size());

    T circle_area = std::numbers::pi_v<T> * radius * radius;
    T total_placed_area = T{0};

    for (const auto& pt : points) {
        Circle<T> candidate{pt, radius};
        bool overlap = false;
        // Must be inside the region
        for (size_t d = 0; d < 2; ++d) {
            if (pt[d] - radius < region.min()[d] ||
                pt[d] + radius > region.max()[d]) {
                overlap = true;
                break;
            }
        }
        if (overlap) continue;
        // Must not overlap any already-placed circle
        for (const auto& existing : placed) {
            if (circles_overlap(candidate, existing)) {
                overlap = true;
                break;
            }
        }
        if (overlap) continue;
        placed.push_back(std::move(candidate));
        total_placed_area += circle_area;
    }

    return total_placed_area / region_area;
}

template <scalar T>
using Circle2 = Circle<T>;

using Circle2f = Circle2<float>;
using Circle2d = Circle2<double>;

template <scalar T>
using CirclePacking2 = CirclePacking<T>;

using CirclePacking2f = CirclePacking2<float>;
using CirclePacking2d = CirclePacking2<double>;

} // namespace geom
