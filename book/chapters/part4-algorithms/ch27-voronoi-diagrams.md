# Chapter 27: Voronoi Diagrams

## 27.1 Introduction

Given a set of *sites* (points) *P* = {*p₁*, …, *pₙ*} in ℝ^d, the Voronoi diagram partitions space into cells **V**(*pᵢ*), where each cell consists of all points closer to *pᵢ* than to any other site. The Delaunay triangulation is the dual graph obtained by connecting sites whose Voronoi cells share an edge.

## 27.2 Mathematical Background

The Voronoi cell for site *pᵢ* is:

**V**(*pᵢ*) = {*x* ∈ ℝ^d | ‖*x* − *pᵢ*‖ ≤ ‖*x* − *pⱼ*‖, ∀*j* ≠ *i*}

Each cell is a convex polytope (the intersection of half-spaces defined by bisector hyperplanes). The Voronoi diagram of *n* points in ℝ^2 has *O*(*n*) edges and vertices.

**Delaunay triangulation** property: no point lies inside the circumcircle of any triangle (the empty circumcircle criterion).

## 27.3 Fortune's Sweep-Line Algorithm (2D)

The classic *O*(*n* log *n*) algorithm maintains a *beach line* (parabolic arcs) and an event queue. Two event types occur:

- **Site events**: insert a new arc into the beach line
- **Circle events**: remove an arc (a Voronoi vertex is created)

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/bbox.h>

#include <queue>
#include <map>
#include <set>
#include <vector>
#include <optional>
#include <expected>
#include <ranges>
#include <algorithm>
#include <print>

namespace geom::voronoi {

template <floating_point T>
struct beach_arc {
    T site_id;
    // Parabolic arc: y = (1/(2*(y_site - l))) * (x - x_site)^2 + (y_site + l)/2
    // where l is the sweep line y-coordinate
};

template <floating_point T>
struct voronoi_vertex {
    point<T> location;
    std::array<std::size_t, 3> sites; // three sites defining this vertex
};

template <floating_point T>
struct voronoi_edge {
    std::size_t site_a, site_b;    // sites on either side
    std::optional<std::size_t> start_vertex;
    std::optional<std::size_t> end_vertex;
    bool is_ray = false;
};

template <floating_point T>
struct voronoi_diagram {
    std::vector<point<T>> sites;
    std::vector<voronoi_vertex<T>> vertices;
    std::vector<voronoi_edge<T>> edges;
    std::vector<std::vector<std::size_t>> cells; // cell per site -> edge indices
};

enum class event_type { site, circle };

template <floating_point T>
struct sweep_event {
    event_type type;
    T y;                    // sweep line position
    std::size_t site_id;    // for site events
    // for circle events (details omitted for brevity)
};

template <point_like Point>
[[nodiscard]] auto fortune_sweep(std::span<const Point> sites)
    -> std::expected<voronoi_diagram<typename Point::value_type>, std::errc>
{
    using T = typename Point::value_type;
    if (sites.size() < 2)
        return std::unexpected(std::errc::invalid_argument);

    voronoi_diagram<T> diagram;
    diagram.sites.assign(sites.begin(), sites.end());

    // Priority queue sorted by decreasing y (top to bottom sweep)
    auto cmp = [](const sweep_event<T>& a, const sweep_event<T>& b) {
        return a.y < b.y;
    };
    std::priority_queue<sweep_event<T>,
                        std::vector<sweep_event<T>>,
                        decltype(cmp)> event_queue{cmp};

    // Initialize with all site events
    for (std::size_t i = 0; i < sites.size(); ++i)
        event_queue.push({event_type::site, sites[i].y(), i});

    // Data structures for beach line and circle events
    // ...
    // (Full Fortune algorithm implementation spans ~300 lines;
    //  the key steps are site insertion, bisector computation,
    //  and circle event detection/processing)

    // Site event handling:
    // 1. Find the arc above the new site (binary search on beach line)
    // 2. Split the arc into left/right
    // 3. Create new edge between old site and new site
    // 4. Add candidate circle events for new triples

    // Circle event handling:
    // 1. Record Voronoi vertex at circle center
    // 2. Remove the middle arc
    // 3. Create two edges meeting at the vertex
    // 4. Remove invalidated circle events, add new ones

    std::println("=== Fortune Sweep Summary ===");
    std::println("Sites       : {}", sites.size());
    std::println("Vertices    : {}", diagram.vertices.size());
    std::println("Edges       : {}", diagram.edges.size());
    std::println("Cells       : {}", diagram.cells.size());

    return diagram;
}

} // namespace geom::voronoi
```

## 27.4 Delaunay Triangulation

The Delaunay triangulation can be computed directly via the **Bowyer–Watson** algorithm or by lifting to the paraboloid in ℝ^3 and computing the lower convex hull of (*pₓ*, *pᵧ*, *pₓ²* + *pᵧ²*).

```cpp
namespace geom::delaunay {

template <point_like Point>
struct triangle {
    std::array<std::size_t, 3> vertices;
    [[nodiscard]] constexpr bool contains_point(const Point& p,
                                                 std::span<const Point> pts) const {
        // In-circle test: is p inside the circumcircle of this triangle?
        const auto& a = pts[vertices[0]];
        const auto& b = pts[vertices[1]];
        const auto& c = pts[vertices[2]];
        auto ax = a.x() - p.x(), ay = a.y() - p.y();
        auto bx = b.x() - p.x(), by = b.y() - p.y();
        auto cx = c.x() - p.x(), cy = c.y() - p.y();
        auto det = (ax*ax + ay*ay) * (bx*cy - cx*by)
                 - (bx*bx + by*by) * (ax*cy - cx*ay)
                 + (cx*cx + cy*cy) * (ax*by - bx*ay);
        return det > 0; // positive = p inside circumcircle (counter-clockwise vertices)
    }
};

template <point_like Point>
[[nodiscard]] auto delaunay_triangulation(std::span<const Point> points)
    -> std::expected<std::vector<triangle<Point>>, std::errc>
{
    // Bowyer-Watson incremental algorithm:
    // 1. Initialize with a large "super-triangle" containing all points
    // 2. For each point p:
    //    a. Find all triangles whose circumcircle contains p
    //    b. Remove them; their union forms a star-shaped cavity
    //    c. Connect p to each edge of the cavity boundary
    return std::unexpected(std::errc::not_supported);
}

} // namespace geom::delaunay
```

## 27.5 Lloyd's Relaxation

An iterative method that moves each site to the centroid of its Voronoi cell, producing a centroidal Voronoi tessellation (CVT):

```cpp
namespace geom::voronoi {

template <floating_point T>
[[nodiscard]] auto lloyd_relaxation(
    std::span<const point<T>> sites,
    std::size_t iterations = 10) -> std::vector<point<T>>
{
    auto current = std::vector(sites.begin(), sites.end());
    for (std::size_t iter = 0; iter < iterations; ++iter) {
        auto diag = fortune_sweep(std::span{current});
        if (!diag) break;

        std::vector<point<T>> new_sites;
        new_sites.reserve(current.size());

        // For each cell, compute centroid (approximated via sampling)
        for (std::size_t i = 0; i < current.size(); ++i) {
            // Integrate over Voronoi cell to get centroid
            // In practice: discretize cell boundary or use Monte Carlo
            new_sites.push_back(current[i]); // Placeholder
        }
        current = std::move(new_sites);

        std::println("Lloyd iteration {} complete", iter + 1);
    }
    return current;
}

} // namespace geom::voronoi
```

## 27.6 Higher Dimensions and Extensions

- **Power diagram**: weighted Voronoi diagram where sites have radii.
- **k-th order Voronoi diagram**: partition by the *k* nearest sites.
- **Möbius diagrams**: Voronoi with non-Euclidean distances.

### Complexity

| Variant | Time | Space |
|---------|------|-------|
| 2D Voronoi (Fortune) | *O*(*n* log *n*) | *O*(*n*) |
| 3D Voronoi | *O*(*n*²) | *O*(*n*²) |
| Delaunay triangulation (2D) | *O*(*n* log *n*) | *O*(*n*) |

## References

1. Fortune, S. (1987). "A sweepline algorithm for Voronoi diagrams." *Algorithmica*, 2(1), 153–174.
2. Bowyer, A. (1981). "Computing Dirichlet tessellations." *The Computer Journal*, 24(2), 162–166.
3. Watson, D. F. (1981). "Computing the *n*-dimensional Delaunay tessellation with application to Voronoi polytopes." *The Computer Journal*, 24(2), 167–172.
4. Lloyd, S. (1982). "Least squares quantization in PCM." *IEEE Transactions on Information Theory*, 28(2), 129–137.
5. Aurenhammer, F., Klein, R., & Lee, D.-T. (2013). *Voronoi Diagrams and Delaunay Triangulations*. World Scientific.
6. Okabe, A., Boots, B., Sugihara, K., & Chiu, S. N. (2000). *Spatial Tessellations: Concepts and Applications of Voronoi Diagrams*, 2nd ed. Wiley.
