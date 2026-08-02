#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

/// Andrew's monotone chain convex hull algorithm (2D).
/// Sorts points lexicographically, then builds the lower and upper hulls
/// in O(n log n) time.
///
/// @param points  Input set of 2D points
/// @return        Convex hull as a CCW polygon, or an empty polygon for < 3 points
template <scalar T>
[[nodiscard]] Polygon<T> convex_hull_andrew(std::span<const Point<T, 2>> points) {
    if (points.size() < 3) return Polygon<T>{};

    std::vector<Point<T, 2>> pts(points.begin(), points.end());

    // Sort lexicographically by x, then y
    std::ranges::sort(pts, [](const auto& a, const auto& b) {
        if (a.x() != b.x()) return a.x() < b.x();
        return a.y() < b.y();
    });

    // Remove duplicate points
    auto [first, last] = std::ranges::unique(pts);
    pts.erase(first, last);

    if (pts.size() < 3) return Polygon<T>{};

    std::vector<Point<T, 2>> hull;
    hull.reserve(pts.size());

    // Build lower hull: keep points that make a CCW turn
    for (const auto& p : pts) {
        while (hull.size() >= 2) {
            const auto& a = hull[hull.size() - 2];
            const auto& b = hull.back();
            if (orientation(a, b, p) <= T{0}) {
                hull.pop_back();
            } else {
                break;
            }
        }
        hull.push_back(p);
    }

    // Build upper hull: traverse in reverse
    size_t lower_size = hull.size();
    for (auto it = pts.rbegin() + 1; it != pts.rend(); ++it) {
        const auto& p = *it;
        while (hull.size() > lower_size) {
            const auto& a = hull[hull.size() - 2];
            const auto& b = hull.back();
            if (orientation(a, b, p) <= T{0}) {
                hull.pop_back();
            } else {
                break;
            }
        }
        hull.push_back(p);
    }

    // Remove the duplicated start point
    hull.pop_back();

    if (hull.size() < 3) return Polygon<T>{};

    return Polygon<T>{std::move(hull)};
}

} // namespace geom
