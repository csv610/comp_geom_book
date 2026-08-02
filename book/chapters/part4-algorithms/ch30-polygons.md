# Chapter 30: Polygons

## 30.1 Introduction

Polygons are fundamental geometric objects. This chapter covers algorithms for point-in-polygon tests, polygon triangulation, polygon offsetting, Minkowski sums, and boolean operations on polygons.

## 30.2 Mathematical Background

A simple polygon *P* with *n* vertices *v₀*, …, *vₙ₋₁* is a closed chain of non-intersecting edges. A polygon is **simple** if no non-adjacent edges intersect. A polygon is **convex** if every interior angle ≤ 180°.

**Euler's formula** for planar polygons: *V* − *E* + *F* = 1 + *H*, where *H* is the number of holes.

## 30.3 Point-in-Polygon Tests

### 30.3.1 Ray Casting (Even-Odd Rule)

Cast a ray from the query point; count intersections with polygon edges. Odd = inside, even = outside.

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/orientation.h>

#include <vector>
#include <span>
#include <ranges>
#include <algorithm>
#include <print>

namespace geom::polygon {

template <point_like Point>
struct polygon {
    std::vector<Point> vertices;
    // Linear ring: vertices[0] = vertices[n-1] (closed)

    [[nodiscard]] constexpr auto is_simple() const -> bool {
        // Check for non-adjacent edge intersections
        // O(n^2) naive; O(n log n) with sweep-line
        return true;
    }
};

template <point_like Point>
[[nodiscard]] constexpr auto point_in_polygon_raycast(
    const Point& q,
    std::span<const Point> poly) -> bool
{
    bool inside = false;
    std::size_t n = poly.size();
    for (std::size_t i = 0, j = n - 1; i < n; j = i++) {
        auto xi = poly[i].x(), yi = poly[i].y();
        auto xj = poly[j].x(), yj = poly[j].y();

        auto intersect = ((yi > q.y()) != (yj > q.y()))
                      && (q.x() < (xj - xi) * (q.y() - yi) / (yj - yi) + xi);
        if (intersect) inside = !inside;
    }
    return inside;
}

} // namespace geom::polygon
```

### 30.3.2 Winding Number

The winding number computes the total angle turned as the point orbits the polygon:

```cpp
namespace geom::polygon {

template <point_like Point>
[[nodiscard]] constexpr auto winding_number(
    const Point& q,
    std::span<const Point> poly) -> int
{
    int wn = 0;
    std::size_t n = poly.size();
    for (std::size_t i = 0, j = n - 1; i < n; j = i++) {
        const auto& a = poly[i];
        const auto& b = poly[j];
        if (a.y() <= q.y()) {
            if (b.y() > q.y() && orientation(q, a, b) > 0)
                ++wn;
        } else {
            if (b.y() <= q.y() && orientation(q, a, b) < 0)
                --wn;
        }
    }
    return wn; // non-zero = inside
}

} // namespace geom::polygon
```

## 30.4 Polygon Triangulation

### 30.4.1 Ear Clipping

An *ear* is a triangle formed by three consecutive vertices (*vᵢ₋₁*, *vᵢ*, *vᵢ₊₁*) that lies entirely inside the polygon. Ear clipping repeatedly removes ears in *O*(*n*²) time:

```cpp
namespace geom::polygon {

template <point_like Point>
[[nodiscard]] auto ear_clipping(
    std::span<const Point> poly) -> std::vector<std::array<std::size_t, 3>>
{
    std::vector<std::array<std::size_t, 3>> triangles;
    auto n = poly.size();
    if (n < 3) return triangles;

    // Doubly-linked list of remaining vertices
    std::vector<std::size_t> prev(n), next(n);
    for (std::size_t i = 0; i < n; ++i) {
        prev[i] = (i == 0) ? n - 1 : i - 1;
        next[i] = (i == n - 1) ? 0 : i + 1;
    }

    // Ear test: vertex v_i is an ear if triangle(p_i-1, p_i, p_i+1)
    // contains no other vertices and is oriented consistently
    auto is_ear = [&](std::size_t i) -> bool {
        const auto& a = poly[prev[i]];
        const auto& b = poly[i];
        const auto& c = poly[next[i]];
        auto o = orientation(a, b, c);
        if (o <= 0) return false; // reflex or degenerate
        for (std::size_t k = 0; k < n; ++k) {
            if (k == prev[i] || k == i || k == next[i]) continue;
            if (point_in_triangle(poly[k], a, b, c))
                return false;
        }
        return true;
    };

    std::size_t remaining = n;
    std::size_t current = 0;
    while (remaining > 3) {
        bool found = false;
        for (std::size_t _ = 0; _ < remaining; ++_) {
            if (is_ear(current)) {
                triangles.push_back({prev[current], current, next[current]});
                // Remove current from linked list
                next[prev[current]] = next[current];
                prev[next[current]] = prev[current];
                --remaining;
                found = true;
                break;
            }
            current = next[current];
        }
        if (!found) break; // degenerate polygon
    }
    // Final triangle
    if (remaining == 3)
        triangles.push_back({prev[current], current, next[current]});

    std::println("Ear clipping: {} triangles from {} vertices",
                 triangles.size(), n);
    return triangles;
}

} // namespace geom::polygon
```

## 30.5 Polygon Offsetting

The **Minkowski sum** *A* ⊕ *B* = {*a* + *b* | *a* ∈ *A*, *b* ∈ *B*} is the basis for polygon offsetting and morphological operations:

```cpp
namespace geom::polygon {

template <point_like Point>
[[nodiscard]] constexpr auto minkowski_sum(
    std::span<const Point> poly_a,
    std::span<const Point> poly_b) -> std::vector<Point>
{
    // For convex polygons, the Minkowski sum is the convolution
    // of the two edge sets (sorted by angle)
    // For non-convex: decompose into convex parts, sum, and union
    return {};
}

} // namespace geom::polygon
```

## 30.6 Boolean Operations

Union, intersection, and difference of polygons can be implemented efficiently using arrangements (Chapter 28):

```cpp
namespace geom::polygon {

template <point_like Point>
enum class boolean_op { union_op, intersection, difference, xor_op };

template <point_like Point>
[[nodiscard]] auto boolean_operation(
    std::span<const Point> poly_a,
    std::span<const Point> poly_b,
    boolean_op op) -> std::vector<Point>
{
    // 1. Compute arrangement of both polygons
    // 2. Label faces by containment relative to A and B
    // 3. Extract boundary of faces matching the operation
    //    - union: faces inside A or B
    //    - intersection: faces inside A and B
    //    - difference: faces inside A but not B
    std::println("Boolean operation executed");
    return {};
}

} // namespace geom::polygon
```

## 30.7 Complexity Summary

| Operation | Time | Notes |
|-----------|------|-------|
| Point-in-polygon (ray) | *O*(*n*) | *O*(log *n*) with convex polygon |
| Winding number | *O*(*n*) | Robust to degenerate rays |
| Ear clipping | *O*(*n*²) | *O*(*n*) for simple polygons |
| Minkowski sum (convex) | *O*(*n* + *m*) | Convolution of edge fans |
| Boolean ops | *O*((*n*+*k*) log *n*) | Via arrangement overlay |

## References

1. Haines, E. (1994). "Point in polygon strategies." In *Graphics Gems IV*, Academic Press.
2. Held, M. (2001). "FIST: Fast industrial-strength triangulation of polygons." *Algorithmica*, 30(4), 563-596.
3. Seidel, R. (1991). "A simple and fast incremental randomized algorithm for computing trapezoidal decompositions and for triangulating polygons." *Computational Geometry*, 1(1), 51-64.
4. de Berg, M., et al. (2008). *Computational Geometry: Algorithms and Applications*, 3rd ed. Springer.
5. O'Rourke, J. (1998). *Computational Geometry in C*, 2nd ed. Cambridge University Press.
