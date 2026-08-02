# Chapter 26: Convex Hull Computations

## 26.1 Introduction

The convex hull of a set of points *S* in ℝ^d is the smallest convex set containing *S*. In computational geometry, convex hull algorithms are foundational, serving as building blocks for many higher-level operations. This chapter covers classic and modern algorithms for computing convex hulls in 2D and 3D.

## 26.2 Mathematical Background

For a point set *S* = {*p₁*, …, *pₙ*}, the convex hull **conv**(*S*) is:

**conv**(*S*) = {*Σᵢ λᵢ pᵢ* | *λᵢ ≥ 0*, *Σᵢ λᵢ = 1*}

In 2D, the convex hull is a convex polygon whose vertices are a subset of *S*. A point is on the hull boundary iff it cannot be expressed as a convex combination of other points in *S*.

**Orientation test** (the key geometric primitive): For three points *a*, *b*, *c*, define

*orient*(*a*, *b*, *c*) = sign((*bₓ − aₓ*)(*cᵧ − aᵧ*) − (*bᵧ − aᵧ*)(*cₓ − aₓ*))

- Positive → counter-clockwise (CCW) turn
- Negative → clockwise (CW) turn
- Zero → collinear

## 26.3 Algorithms

### 26.3.1 Andrew's Monotone Chain (2D)

Sort points lexicographically by (*x*, *y*), then construct the lower and upper hulls via Graham-like scans.

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/orientation.h>

#include <algorithm>
#include <ranges>
#include <vector>
#include <stack>
#include <expected>

namespace geom::hull {

template <point_like Point>
using hull_result = std::expected<std::vector<Point>, std::errc>;

template <point_like Point>
[[nodiscard]] constexpr auto monotone_chain(
    std::span<const Point> points) -> hull_result<Point>
{
    if (points.size() < 3)
        return std::unexpected(std::errc::invalid_argument);

    std::vector<Point> sorted(points.begin(), points.end());
    std::ranges::sort(sorted, [](const auto& a, const auto& b) {
        if (approx_equal(a.x(), b.x())) return a.y() < b.y();
        return a.x() < b.x();
    });

    auto build_half = [&](std::vector<Point>& hull) {
        for (const auto& p : sorted) {
            while (hull.size() >= 2) {
                const auto& a = hull[hull.size() - 2];
                const auto& b = hull.back();
                auto o = orientation(a, b, p);
                if constexpr (std::floating_point<decltype(o)>)
                    if (approx_zero(o)) o = 0;
                // For lower hull: >0 removes last point
                // For upper hull: <0 removes last point
                if (o > 0) break;
                hull.pop_back();
            }
            hull.push_back(p);
        }
    };

    std::vector<Point> lower;
    build_half(lower);

    std::vector<Point> upper;
    std::ranges::reverse(sorted);
    build_half(upper);

    // Combine (drop duplicated endpoints)
    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());

    return lower;
}

} // namespace geom::hull
```

### 26.3.2 Graham Scan

A radial sweep about the lowest point:

```cpp
namespace geom::hull {

template <point_like Point>
[[nodiscard]] constexpr auto graham_scan(
    std::span<const Point> points) -> hull_result<Point>
{
    if (points.size() < 3)
        return std::unexpected(std::errc::invalid_argument);

    // Find lowest (then leftmost) point
    auto pivot = *std::ranges::min_element(points, [](const auto& a, const auto& b) {
        if (approx_equal(a.y(), b.y())) return a.x() < b.x();
        return a.y() < b.y();
    });

    std::vector<Point> sorted;
    sorted.reserve(points.size());
    for (const auto& p : points)
        if (p != pivot) sorted.push_back(p);

    // Sort by polar angle relative to pivot
    std::ranges::sort(sorted, [&](const auto& a, const auto& b) {
        auto o = orientation(pivot, a, b);
        if (!approx_zero(o)) return o > 0;
        return squared_distance(pivot, a) < squared_distance(pivot, b);
    });

    // Graham scan
    std::vector<Point> hull{pivot};
    for (const auto& p : sorted) {
        while (hull.size() >= 2) {
            const auto& a = hull[hull.size() - 2];
            const auto& b = hull.back();
            auto o = orientation(a, b, p);
            if constexpr (std::floating_point<decltype(o)>)
                if (approx_zero(o)) o = 0;
            if (o > 0) break;
            hull.pop_back();
        }
        hull.push_back(p);
    }

    return hull;
}

} // namespace geom::hull
```

### 26.3.3 QuickHull (2D/3D)

QuickHull follows the divide-and-conquer paradigm, finding extreme points and recursively computing the hull of points outside each edge.

```cpp
namespace geom::hull {

template <point_like Point>
[[nodiscard]] constexpr auto quickhull(
    std::span<const Point> points) -> hull_result<Point>
{
    if (points.size() < 3)
        return std::unexpected(std::errc::invalid_argument);

    auto [min_x, max_x] = std::ranges::minmax_element(
        points, [](const auto& a, const auto& b) { return a.x() < b.x(); });

    std::vector<Point> hull;
    auto add_hull = [&](this const auto& self,
                        const Point& a, const Point& b,
                        std::span<const Point> pts) -> void {
        if (pts.empty()) return;
        auto farthest = std::ranges::max_element(pts, [&](const auto& p, const auto& q) {
            return std::abs(orientation(a, b, p)) < std::abs(orientation(a, b, q));
        });
        hull.push_back(*farthest);

        std::vector<Point> left_set, right_set;
        for (const auto& p : pts) {
            if (&p == &*farthest) continue;
            if (orientation(a, *farthest, p) > 0)
                left_set.push_back(p);
            else if (orientation(*farthest, b, p) > 0)
                right_set.push_back(p);
        }
        self(a, *farthest, left_set);
        self(*farthest, b, right_set);
    };

    hull.push_back(*min_x);
    hull.push_back(*max_x);

    std::vector<Point> left, right;
    for (const auto& p : points) {
        auto o = orientation(*min_x, *max_x, p);
        if (o > 0) left.push_back(p);
        else if (o < 0) right.push_back(p);
    }

    add_hull(*min_x, *max_x, left);
    add_hull(*max_x, *min_x, right);

    return hull;
}

} // namespace geom::hull
```

## 26.4 Output-Sensitive Algorithms

The **Kirkpatrick–Seidel** algorithm runs in *O*(*n* log *h*) where *h* is the number of hull vertices. It uses divide-and-conquer over the sorted *x*-coordinates, computing upper and lower bridges recursively:

1. Partition points by median *x*-coordinate
2. Find upper bridge (the edge crossing the median line)
3. Recurse on left and right subsets

## 26.5 3D Convex Hull

For 3D hulls, the incremental algorithm with conflict lists runs in *O*(*n*²) worst-case but *O*(*n* log *n*) expected. Each new point either is interior or replaces a set of visible facets. The data structure maintains a DCEL of the hull surface.

```cpp
namespace geom::hull {

template <point_3d_like Point3>
[[nodiscard]] constexpr auto convex_hull_3d(
    std::span<const Point3> points) -> hull_result<Point3>
{
    // Incremental algorithm sketch:
    // 1. Initialize tetrahedron from 4 non-coplanar points
    // 2. For each remaining point:
    //    a. Find all facets visible from point
    //    b. Remove visible facets
    //    c. Create new facets connecting point to horizon edges
    // 3. Return vertex set of final hull
    //
    // Conflict lists (point -> facet) main: O(n log n) expected
    return hull_result<Point3>{};
}

} // namespace geom::hull
```

## 26.6 Robustness Considerations

- Use exact arithmetic for orientation to avoid degenerate cases.
- For floating-point inputs, consider `CGAL::Exact_predicates_inexact_constructions_kernel`.
- Collinear points, coincident points, and nearly-collinear configurations require careful handling.

## References

1. Andrew, A. M. (1979). "Another efficient algorithm for convex hulls in two dimensions." *Information Processing Letters*, 9(5), 216–219.
2. Graham, R. L. (1972). "An efficient algorithm for determining the convex hull of a finite planar set." *Information Processing Letters*, 1(4), 132–133.
3. Barber, C. B., Dobkin, D. P., & Huhdanpaa, H. (1996). "The Quickhull algorithm for convex hulls." *ACM Transactions on Mathematical Software*, 22(4), 469–483.
4. Kirkpatrick, D. G., & Seidel, R. (1986). "The ultimate planar convex hull algorithm?" *SIAM Journal on Computing*, 15(1), 287–299.
5. Preparata, F. P., & Shamos, M. I. (1985). *Computational Geometry: An Introduction*. Springer.
6. de Berg, M., Cheong, O., van Kreveld, M., & Overmars, M. (2008). *Computational Geometry: Algorithms and Applications*, 3rd ed. Springer.
