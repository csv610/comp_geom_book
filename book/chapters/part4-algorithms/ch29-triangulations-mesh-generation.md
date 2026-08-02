# Chapter 29: Triangulations and Mesh Generation

## 29.1 Introduction

Triangulation decomposes a domain into a set of triangles meeting edge-to-edge. Mesh generation builds a computational mesh suitable for finite element analysis, computer graphics, and geographic information systems. This chapter covers the fundamental algorithms for constructing and refining triangulations.

## 29.2 Mathematical Background

A triangulation of a point set *P* is a maximal set of non-crossing edges connecting points of *P*. The Delaunay triangulation maximizes the minimum angle among all triangulations of *P*.

**Delaunay condition**: For any triangle in the triangulation, its circumcircle contains no other point of *P*.

**Constrained Delaunay Triangulation (CDT)**: A triangulation that respects a set of non-intersecting constraint edges and satisfies the Delaunay condition where possible.

## 29.3 Delaunay Triangulation

### 29.3.1 Bowyer–Watson Algorithm

An incremental algorithm that inserts points one at a time:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/bbox.h>

#include <vector>
#include <array>
#include <algorithm>
#include <ranges>
#include <expected>
#include <print>

namespace geom::triangulation {

template <point_like Point>
struct triangle {
    std::array<std::size_t, 3> v;
};

template <point_like Point>
struct triangulation {
    std::vector<Point> vertices;
    std::vector<triangle<Point>> triangles;

    [[nodiscard]] constexpr auto in_circle(
        const triangle<Point>& tri,
        const Point& p) const -> bool
    {
        const auto& a = vertices[tri.v[0]];
        const auto& b = vertices[tri.v[1]];
        const auto& c = vertices[tri.v[2]];

        auto ax = a.x() - p.x(), ay = a.y() - p.y();
        auto bx = b.x() - p.x(), by = b.y() - p.y();
        auto cx = c.x() - p.x(), cy = c.y() - p.y();

        auto det = (ax*ax + ay*ay) * (bx*cy - cx*by)
                 - (bx*bx + by*by) * (ax*cy - cx*ay)
                 + (cx*cx + cy*cy) * (ax*by - bx*ay);
        return det > 0;
    }
};

template <point_like Point>
[[nodiscard]] auto bowyer_watson(
    const triangulation<Point>& initial,
    std::span<const Point> new_points)
    -> std::expected<triangulation<Point>, std::errc>
{
    triangulation<Point> result = initial;
    result.vertices.insert(result.vertices.end(),
                           new_points.begin(), new_points.end());

    for (std::size_t pi = initial.vertices.size();
         pi < result.vertices.size(); ++pi) {
        const auto& p = result.vertices[pi];

        // 1. Find all triangles whose circumcircle contains p
        std::vector<std::size_t> bad;
        for (std::size_t ti = 0; ti < result.triangles.size(); ++ti)
            if (result.in_circle(result.triangles[ti], p))
                bad.push_back(ti);

        // 2. Build cavity boundary
        struct edge { std::size_t a, b; };
        std::vector<edge> boundary;

        for (auto ti : bad) {
            const auto& t = result.triangles[ti];
            for (int j = 0; j < 3; ++j) {
                edge e{t.v[j], t.v[(j + 1) % 3]};
                if (e.a > e.b) std::swap(e.a, e.b);
                auto it = std::ranges::find_if(boundary, [&](const edge& be) {
                    return be.a == e.a && be.b == e.b;
                });
                if (it != boundary.end())
                    boundary.erase(it);
                else
                    boundary.push_back(e);
            }
        }

        // 3. Remove bad triangles (reverse order)
        std::ranges::sort(bad, std::greater{});
        for (auto ti : bad)
            result.triangles.erase(
                result.triangles.begin() + static_cast<std::ptrdiff_t>(ti));

        // 4. Create new triangles
        for (const auto& e : boundary)
            result.triangles.push_back({{e.a, e.b, pi}});
    }

    // Remove triangles involving super-triangle vertices
    std::println("Bowyer-Watson: {} vertices -> {} triangles",
                 result.vertices.size(), result.triangles.size());
    return result;
}

} // namespace geom::triangulation
```

### 29.3.2 Delaunay via Convex Hull

The Delaunay triangulation in 2D can be obtained by computing the **lower convex hull** of lifted points (*pₓ*, *pᵧ*, *pₓ²* + *pᵧ²*) in ℝ³:

```cpp
namespace geom::triangulation {

template <point_like Point>
[[nodiscard]] auto delaunay_via_lifting(
    std::span<const Point> points)
    -> std::expected<triangulation<Point>, std::errc>
{
    // Lift each point onto z = x^2 + y^2, compute 3D convex hull,
    // project downward-facing facets back to 2D
    return std::unexpected(std::errc::not_supported);
}

} // namespace geom::triangulation
```

## 29.4 Constrained Delaunay Triangulation

CDT ensures that specified constraint edges appear in the triangulation. The algorithm uses edge flipping to enforce constraints:

```
Algorithm: CDT(P, constraints)
 1. Build unconstrained DT of P
 2. For each constraint edge (a, b):
    a. If (a, b) is not present, find the sequence of edges crossing (a, b)
    b. Flip crossing edges until (a, b) appears
 3. Return triangulation
```

```cpp
namespace geom::triangulation {

template <point_like Point>
struct constrained_edge {
    std::size_t a, b;
};

template <point_like Point>
[[nodiscard]] auto constrained_delaunay(
    std::span<const Point> points,
    std::span<const constrained_edge<Point>> constraints)
    -> std::expected<triangulation<Point>, std::errc>
{
    // Build unconstrained DT
    auto tri = delaunay_via_lifting(points);
    if (!tri) return tri;

    for (const auto& ce : constraints) {
        // Edge-flip to introduce constraint
        bool present = false;
        // ...flip crossing edges until ce appears
        std::println("Constrained edge ({}, {}) {}", ce.a, ce.b,
                     present ? "present" : "failed");
    }
    return tri;
}

} // namespace geom::triangulation
```

## 29.5 Mesh Refinement

### 29.5.1 Ruppert's Algorithm

Refines a constrained Delaunay mesh to satisfy minimum angle and maximum area criteria:

```
Algorithm: Ruppert(mesh, theta_min)
 1. Queue skinny triangles and encroached segments
 2. While queue not empty:
    a. Pop element
    b. If triangle is skinny (min angle < theta_min):
       - Insert circumcenter, retriangulate cavity
    c. If segment is encroached:
       - Split at midpoint
 3. Return refined mesh
```

```cpp
namespace geom::mesh {

template <point_like Point>
struct refinement_params {
    double min_angle_deg = 20.0;
    double max_area = 0.0;
    std::size_t max_vertices = 50000;
};

template <point_like Point>
[[nodiscard]] auto refine(
    const triangulation::triangulation<Point>& input,
    const refinement_params<Point>& params)
    -> triangulation::triangulation<Point>
{
    auto result = input;
    std::println("Refining: {} triangles, min_angle={} deg, max_area={}",
                 result.triangles.size(), params.min_angle_deg, params.max_area);
    // Ruppert iteration
    return result;
}

} // namespace geom::mesh
```

### 29.5.2 Chew's Algorithm

Chew's second algorithm guarantees all angles between 30° and 120° by inserting circumcenters of skinny triangles.

## 29.6 Quality Measures

| Measure | Definition | Ideal |
|---------|-----------|-------|
| Aspect ratio | Circumradius / inradius | 2 |
| Min angle | Smallest angle in mesh | >= 30 deg |
| Max angle | Largest angle in mesh | <= 120 deg |

## References

1. Bowyer, A. (1981). "Computing Dirichlet tessellations." *The Computer Journal*, 24(2), 162-166.
2. Watson, D. F. (1981). "Computing the *n*-dimensional Delaunay tessellation." *The Computer Journal*, 24(2), 167-172.
3. Ruppert, J. (1995). "A Delaunay refinement algorithm for quality 2-dimensional mesh generation." *Journal of Algorithms*, 18(3), 548-585.
4. Chew, L. P. (1993). "Guaranteed-quality mesh generation for curved surfaces." *Proc. 9th ACM Symposium on Computational Geometry*, 274-280.
5. Shewchuk, J. R. (2002). "Delaunay refinement algorithms for triangular mesh generation." *Computational Geometry*, 22(1-3), 21-74.
6. de Berg, M., et al. (2008). *Computational Geometry: Algorithms and Applications*, 3rd ed. Springer.
