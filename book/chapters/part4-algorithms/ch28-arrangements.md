# Chapter 28: Arrangements

## 28.1 Introduction

An arrangement of geometric objects (lines, segments, curves) is the decomposition of space induced by their intersections. Arrangements of lines and line segments are fundamental to many geometric problems, including motion planning, map overlay, and boolean operations on polygons.

## 28.2 Mathematical Background

An arrangement **A**(*S*) of a set *S* of geometric objects partitions ℝ^d into cells of dimensions 0 (vertices), 1 (edges), and 2 (faces). For *n* lines in ℝ^2, the arrangement has at most *n*(*n*−1)/2 vertices, *n*² edges, and *n*²/2 + *n*/2 + 1 faces.

**Zone theorem**: The total complexity of all cells intersected by a single additional line (or curve) is *O*(*n*) for arrangements of *n* lines.

## 28.3 The Doubly-Connected Edge List (DCEL)

The DCEL is the canonical data structure for representing planar subdivisions:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <vector>
#include <optional>
#include <memory>
#include <concepts>
#include <ranges>
#include <algorithm>
#include <print>

namespace geom::arrangement {

template <floating_point T>
struct vertex {
    point<T> p;
    std::size_t id;
    // One incident half-edge (outgoing)
    std::optional<std::size_t> incident_edge;
};

template <floating_point T>
struct half_edge {
    std::size_t id;
    std::size_t origin;                    // vertex id
    std::optional<std::size_t> twin;       // opposite half-edge
    std::optional<std::size_t> next;       // next on same face
    std::optional<std::size_t> prev;       // previous on same face
    std::optional<std::size_t> face;       // incident face
};

template <floating_point T>
struct face {
    std::size_t id;
    std::optional<std::size_t> outer;      // bounding half-edge
    std::vector<std::size_t> inner;        // holes (half-edges)
    bool is_unbounded = false;
};

template <floating_point T>
struct arrangement {
    std::vector<vertex<T>> vertices;
    std::vector<half_edge<T>> half_edges;
    std::vector<face<T>> faces;

    [[nodiscard]] constexpr auto new_vertex(const point<T>& p) -> std::size_t {
        auto id = vertices.size();
        vertices.push_back({p, id, std::nullopt});
        return id;
    }

    [[nodiscard]] constexpr auto new_half_edge(std::size_t origin_id) -> std::size_t {
        auto id = half_edges.size();
        half_edges.push_back({
            .id = id,
            .origin = origin_id,
            .twin = std::nullopt,
            .next = std::nullopt,
            .prev = std::nullopt,
            .face = std::nullopt
        });
        return id;
    }

    constexpr void set_twins(std::size_t e1, std::size_t e2) {
        half_edges[e1].twin = e2;
        half_edges[e2].twin = e1;
    }

    void print_statistics() const {
        std::println("=== Arrangement Statistics ===");
        std::println("Vertices   : {}", vertices.size());
        std::println("Half-edges : {}", half_edges.size());
        std::println("Faces      : {}", faces.size());

        std::size_t bounded = std::ranges::count_if(faces, [](const auto& f) {
            return !f.is_unbounded;
        });
        std::println("Bounded faces : {}", bounded);
        std::println("Unbounded face: {}", faces.size() - bounded);
    }
};

} // namespace geom::arrangement
```

## 28.4 Sweep-Line for Line Segment Intersection

The Bentley–Ottmann algorithm computes all *k* intersections among *n* line segments in *O*((*n* + *k*) log *n*) time:

```cpp
namespace geom::arrangement {

template <floating_point T>
struct segment {
    point<T> source, target;
    std::size_t id;
};

template <floating_point T>
struct sweep_event {
    point<T> p;
    enum { left_endpoint, right_endpoint, intersection } type;
    std::size_t segment_id;
};

template <point_like Point>
[[nodiscard]] auto compute_intersections(
    std::span<const segment<typename Point::value_type>> segs)
    -> std::expected<std::vector<point<typename Point::value_type>>, std::errc>
{
    using T = typename Point::value_type;
    std::vector<point<T>> intersections;

    // Priority queue of events (sorted by y, then x)
    // Status structure: balanced BST of segments by current x-order
    //
    // Algorithm:
    // 1. Initialize queue with all segment endpoints
    // 2. While queue not empty:
    //    a. Pop top event
    //    b. Handle accordingly:
    //       - Left endpoint: insert segment, check neighbors for intersection
    //       - Right endpoint: remove segment, check new neighbors
    //       - Intersection: swap order, record point, check new neighbors
    // 3. Return all recorded intersection points
    //
    // Status comparison: segments ordered by their y-coordinate at
    // the current sweep-line x-position

    std::println("Processing {} segments for intersections", segs.size());
    return intersections; // full implementation omitted for brevity
}

} // namespace geom::arrangement
```

### 28.4.1 Planar Map Overlay

The overlay of two arrangements **A**(*S*) and **A**(*T*) produces a new arrangement where each cell is labeled by the pair of cells from the inputs that contain it. This is the basis for boolean operations on polygons.

```cpp
namespace geom::arrangement {

template <floating_point T>
[[nodiscard]] auto overlay(
    const arrangement<T>& arr1,
    const arrangement<T>& arr2) -> arrangement<T>
{
    arrangement<T> result;
    // 1. Merge vertices from both arrangements
    // 2. Split edges at intersection points
    // 3. Trace new faces using DCEL traversal
    // 4. Label faces by origin pair

    std::println("Overlaying arrangements (V1={}, V2={})",
                 arr1.vertices.size(), arr2.vertices.size());
    return result;
}

} // namespace geom::arrangement
```

## 28.5 Arrangements of Curves

Beyond lines and segments, arrangements can be defined for:
- **Circles and circular arcs** (each pair can intersect in up to 2 points)
- **Conic sections** (quadratic curves)
- **Algebraic curves** (arbitrary degree)

The sweep-line generalizes to *Bézier curves* and *splines* using adaptive numerical methods.

## 28.6 Complexity and Extensions

| Parameter | 2D Lines | 2D Segments (*k* intersections) | 3D Planes |
|-----------|----------|--------------------------------|-----------|
| Vertices | *O*(*n*²) | *O*(*n* + *k*) | *O*(*n*³) |
| Edges | *O*(*n*²) | *O*(*n* + *k*) | *O*(*n*³) |
| Faces | *O*(*n*²) | *O*(*n* + *k*) | *O*(*n*³) |

### Enumeration

Traversing all faces of an arrangement can be done in linear time in the number of cells:

```cpp
namespace geom::arrangement {

template <floating_point T>
void enumerate_faces(const arrangement<T>& arr) {
    for (const auto& f : arr.faces) {
        std::println("Face {}: outer={} inner={} unbounded={}",
                     f.id,
                     f.outer.has_value() ? std::to_string(*f.outer) : "none",
                     f.inner.size(),
                     f.is_unbounded);

        // Walk the boundary using next pointers
        if (f.outer) {
            std::size_t e = *f.outer;
            do {
                const auto& he = arr.half_edges[e];
                const auto& v = arr.vertices[he.origin];
                std::println("  -> vertex ({}, {}) at half-edge {}",
                             v.p.x(), v.p.y(), e);
                e = *he.next;
            } while (e != *f.outer);
        }
    }
}

} // namespace geom::arrangement
```

## References

1. Bentley, J. L., & Ottmann, T. A. (1979). "Algorithms for reporting and counting geometric intersections." *IEEE Transactions on Computers*, C-28(9), 643–647.
2. de Berg, M., Cheong, O., van Kreveld, M., & Overmars, M. (2008). *Computational Geometry: Algorithms and Applications*, 3rd ed. Springer.
3. Edelsbrunner, H. (1987). *Algorithms in Combinatorial Geometry*. Springer.
4. Halperin, D. (2004). "Arrangements." In *Handbook of Discrete and Computational Geometry*, 2nd ed., CRC Press.
5. Fogel, E., Halperin, D., & Wein, R. (2012). *CGAL Arrangements and Their Applications*. Springer.
