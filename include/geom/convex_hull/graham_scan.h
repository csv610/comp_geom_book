#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

/// Graham scan convex hull algorithm (2D).
/// Finds the point with lowest y (leftmost tie-break), sorts the remaining
/// points by polar angle, then scans with a stack in O(n log n) time.
///
/// @param points  Input set of 2D points
/// @return        Convex hull as a CCW polygon, or an empty polygon for < 3 points
template <scalar T>
[[nodiscard]] Polygon<T> convex_hull_graham(std::span<const Point<T, 2>> points) {
    if (points.size() < 3) return Polygon<T>{};

    std::vector<Point<T, 2>> pts(points.begin(), points.end());

    // Remove duplicate points
    std::ranges::sort(pts);
    auto [first, last] = std::ranges::unique(pts);
    pts.erase(first, last);

    if (pts.size() < 3) return Polygon<T>{};

    // Find pivot: lowest y, then leftmost x
    auto pivot_it = std::ranges::min_element(pts, [](const auto& a, const auto& b) {
        if (a.y() != b.y()) return a.y() < b.y();
        return a.x() < b.x();
    });

    std::swap(pts[0], *pivot_it);
    const Point<T, 2> pivot = pts[0];

    // Sort by polar angle relative to pivot (CCW).
    // For collinear points the nearest comes first so that the farthest
    // survives the scan (the orientation test will pop intermediate points).
    std::ranges::sort(pts.begin() + 1, pts.end(), [&pivot](const auto& a, const auto& b) {
        T o = orientation(pivot, a, b);
        if (o != T{0}) return o > T{0};
        return pivot.squared_distance(a) < pivot.squared_distance(b);
    });

    // Graham scan
    std::vector<Point<T, 2>> hull;
    hull.reserve(pts.size());
    hull.push_back(pivot);

    for (size_t i = 1; i < pts.size(); ++i) {
        const auto& p = pts[i];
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

    // Pop the last vertex if it coincides with the start
    if (hull.size() >= 2 && hull.front() == hull.back()) {
        hull.pop_back();
    }

    if (hull.size() < 3) return Polygon<T>{};

    return Polygon<T>{std::move(hull)};
}

} // namespace geom
