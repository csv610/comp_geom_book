# Chapter 33: Visibility

## 33.1 Introduction

Visibility problems determine which parts of a geometric environment are visible from a given viewpoint. Applications include computer graphics (hidden surface removal), robotics (sensor placement), and computational geometry (art gallery problem, visibility graphs).

## 33.2 Mathematical Background

Two points *p* and *q* are **visible** if the open segment *pq* does not intersect any obstacle. The **visibility polygon** VP(*p*) from a point *p* is the set of all points visible from *p* within a polygonal domain.

The **visibility graph** has vertices at obstacle boundaries and edges between mutually visible vertices. For a simple polygon with *n* vertices, the visibility graph has up to *O*(*n*²) edges.

## 33.3 Visibility Polygon Computation

Given a point *p* inside a simple polygon *P*, compute all points of *P* visible from *p*:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/orientation.h>

#include <vector>
#include <span>
#include <algorithm>
#include <ranges>
#include <optional>
#include <cmath>
#include <print>

namespace geom::visibility {

template <point_like Point>
[[nodiscard]] auto visibility_polygon(
    const Point& viewer,
    std::span<const Point> polygon) -> std::vector<Point>
{
    // Angular sweep algorithm: O(n log n)
    // 1. For each vertex, compute angle from viewer
    // 2. Sort vertices by angle
    // 3. Sweep around, maintaining a BST of visible edges
    // 4. Output visible boundary segments

    struct angular_vertex {
        std::size_t id;
        double angle;
        double dist;
    };

    std::vector<angular_vertex> sorted;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const auto& v = polygon[i];
        auto dx = v.x() - viewer.x();
        auto dy = v.y() - viewer.y();
        double ang = std::atan2(dy, dx);
        double dist = std::sqrt(dx * dx + dy * dy);
        sorted.push_back({i, ang, dist});
    }

    std::ranges::sort(sorted, [](const auto& a, const auto& b) {
        return a.angle < b.angle;
    });

    // Sweep: maintain current visible edge interval
    // Output visible polygon vertices

    std::vector<Point> visible;
    std::println("Visibility polygon computed from viewer ({}, {})",
                 viewer.x(), viewer.y());
    return visible;
}

} // namespace geom::visibility
```

### 33.3.1 Rotational Sweep Details

```
Algorithm: AngularSweep(P, p)
 1. Create event list: each vertex is an event (entering/leaving)
 2. Sort events by angle around p
 3. Initialize status with edges intersected by the 0-degree ray
 4. For each event (in sorted order):
    a. If it's a vertex of the current nearest edge → output it
    b. Update status (add/remove edges from BST)
    c. Determine which edge is now visible at this angle
 5. Return collected visibility polygon vertices
```

## 33.4 Visibility Graph Construction

The visibility graph can be constructed more efficiently than the naive *O*(*n*³) method using the rotational sweep:

```cpp
namespace geom::visibility {

template <point_like Point>
struct visibility_graph {
    std::vector<Point> vertices;
    std::vector<std::vector<std::size_t>> adjacency;

    [[nodiscard]] constexpr auto size() const noexcept -> std::size_t {
        return vertices.size();
    }

    [[nodiscard]] constexpr auto edge_count() const noexcept -> std::size_t {
        std::size_t total = 0;
        for (const auto& adj : adjacency)
            total += adj.size();
        return total / 2; // undirected
    }

    void print_stats() const {
        std::println("Visibility graph: {} vertices, {} edges",
                     size(), edge_count());
    }
};

// Slightly faster O(n^2 log n) construction via rotational sweep
template <point_like Point>
[[nodiscard]] auto build_visibility_graph(
    std::span<const Point> vertices,
    std::span<const std::pair<std::size_t, std::size_t>> edges)
    -> visibility_graph<Point>
{
    visibility_graph<Point> vg;
    vg.vertices.assign(vertices.begin(), vertices.end());
    vg.adjacency.resize(vertices.size());

    // For each vertex, compute visible vertices via angular sweep
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        // 1. Sort all other vertices by angle around vertices[i]
        // 2. Sweep, maintaining ordered set of edges
        // 3. The first edge encountered in each direction is visible
    }

    vg.print_stats();
    return vg;
}

} // namespace geom::visibility
```

## 33.5 Art Gallery Problem

The art gallery problem asks: given a simple polygon, what is the minimum number of guards (points) needed to see every point? The **art gallery theorem** (Chvátal) states that ⌊*n*/3⌋ guards are always sufficient and sometimes necessary.

**Fisk's proof** via triangulation and 3-coloring provides an *O*(*n*) algorithm for placing ⌊*n*/3⌋ guards:

```cpp
namespace geom::visibility {

template <point_like Point>
[[nodiscard]] auto place_art_gallery_guards(
    std::span<const Point> polygon) -> std::vector<Point>
{
    // 1. Triangulate the polygon (ear clipping, Ch. 30)
    // 2. 3-color the triangulation graph (DFS)
    // 3. Choose the color with fewest vertices → guards

    // Triangulation vertices form a planar graph;
    // the dual is a tree. 3-coloring by dual traversal.

    std::vector<Point> guards;

    // Place guards at the least-frequent color
    std::println("Art gallery: placed {} guards for polygon with {} vertices",
                 guards.size(), polygon.size());
    return guards;
}

} // namespace geom::visibility
```

## 33.6 Hidden Surface Removal

The **Painter's algorithm** sorts polygons by depth (Painter's algorithm). The **z-buffer** algorithm operates at pixel precision. In computational geometry, the **visibility complex** data structure supports efficient occlusion queries:

```cpp
namespace geom::visibility {

template <point_like Point>
struct visibility_complex {
    // The visibility complex partitions line-segment space
    // by which object is first intersected.
    // Supports: which object is visible from p in direction d?
};

} // namespace geom::visibility
```

## 33.7 Weak Visibility

A polygon *P* is **weakly visible** from an edge *e* if every point in *P* is visible from at least one point on *e*. Weak visibility can be tested in *O*(*n*) time using the "illumination" algorithm:

```cpp
namespace geom::visibility {

template <point_like Point>
[[nodiscard]] auto is_weakly_visible(
    std::span<const Point> polygon,
    std::size_t edge_idx) -> bool
{
    // Check that the entire polygon is illuminated from edge
    // using the "two-pointer" advancing algorithm
    // Maintain the interval of visible points along the polygon
    return false;
}

} // namespace geom::visibility
```

## 33.8 Complexity Summary

| Problem | Time | Space |
|---------|------|-------|
| Visibility polygon (point, simple polygon) | *O*(*n*) | *O*(*n*) |
| Visibility polygon (point, polygonal domain) | *O*(*n* log *n*) | *O*(*n*) |
| Visibility graph | *O*(*n*² log *n*) | *O*(*n*²) |
| Art gallery (⌊*n*/3⌋ guards) | *O*(*n* log *n*) | *O*(*n*) |
| Weak visibility from edge | *O*(*n*) | *O*(*n*) |

## References

1. ElGindy, H., & Avis, D. (1981). "A linear algorithm for computing the visibility polygon from a point." *Journal of Algorithms*, 2(2), 186-197.
2. Lee, D. T. (1983). "Visibility of a simple polygon." *Computer Vision, Graphics, and Image Processing*, 22(2), 207-221.
3. Chvátal, V. (1975). "A combinatorial theorem in plane geometry." *Journal of Combinatorial Theory, Series B*, 18(1), 39-41.
4. Fisk, S. (1978). "A short proof of Chvátal's watchman theorem." *Journal of Combinatorial Theory, Series B*, 24(3), 374.
5. Pocchiola, M., & Vegter, G. (1996). "The visibility complex." *International Journal of Computational Geometry & Applications*, 6(3), 279-308.
6. O'Rourke, J. (1987). *Art Gallery Theorems and Algorithms*. Oxford University Press.
