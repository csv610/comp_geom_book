# Chapter 31: Shortest Paths and Networks

## 31.1 Introduction

Geometric shortest path problems arise in robotics, GIS, and network design. This chapter covers Euclidean shortest paths, the visibility graph, the funnel algorithm, and minimum spanning trees in geometric settings.

## 31.2 Mathematical Background

A **Euclidean shortest path** between two points in a planar domain is a piecewise-linear path that does not cross any obstacles. In a polygonal domain with *n* vertices, the shortest path avoids the interior of obstacles and has vertices at obstacle vertices.

**Geometric graph**: A graph whose vertices are points in ℝ^d and whose edges have weights equal to the Euclidean distance between their endpoints.

## 31.3 Visibility Graph

The visibility graph **VG**(*P*) for a set of polygonal obstacles contains an edge between every pair of vertices that can "see" each other (the open segment does not intersect any obstacle interior).

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/orientation.h>

#include <vector>
#include <queue>
#include <span>
#include <optional>
#include <expected>
#include <ranges>
#include <algorithm>
#include <print>
#include <cmath>
#include <unordered_map>

namespace geom::shortest_path {

template <point_like Point>
struct obstacle {
    std::vector<Point> vertices; // closed polygon
};

template <point_like Point>
struct visibility_edge {
    std::size_t from, to;
    double weight;
    auto operator<=>(const visibility_edge&) const = default;
};

template <point_like Point>
[[nodiscard]] auto compute_visibility_graph(
    std::span<const obstacle<Point>> obstacles)
    -> std::vector<visibility_edge<Point>>
{
    std::vector<Point> all_vertices;
    std::vector<visibility_edge<Point>> edges;

    for (const auto& obs : obstacles)
        all_vertices.insert(all_vertices.end(),
                            obs.vertices.begin(), obs.vertices.end());

    // Naive O(n^3): for each pair, check all obstacle edges for intersection
    auto visible = [&](std::size_t i, std::size_t j) -> bool {
        const auto& a = all_vertices[i];
        const auto& b = all_vertices[j];
        for (const auto& obs : obstacles) {
            std::size_t m = obs.vertices.size();
            for (std::size_t k = 0; k < m; ++k) {
                const auto& c = obs.vertices[k];
                const auto& d = obs.vertices[(k + 1) % m];
                if (segments_cross_proper(a, b, c, d))
                    return false;
                // Also check if midpoint is inside obstacle
            }
        }
        return true;
    };

    std::size_t n = all_vertices.size();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            if (visible(i, j)) {
                auto dx = all_vertices[j].x() - all_vertices[i].x();
                auto dy = all_vertices[j].y() - all_vertices[i].y();
                double w = std::sqrt(dx * dx + dy * dy);
                edges.push_back({i, j, w});
            }
        }
    }

    std::println("Visibility graph: {} vertices, {} edges", n, edges.size());
    return edges;
}

} // namespace geom::shortest_path
```

### 31.3.1 Dijkstra on the Visibility Graph

```cpp
namespace geom::shortest_path {

template <point_like Point>
[[nodiscard]] auto shortest_path_via_visibility(
    const Point& start, const Point& end,
    std::span<const obstacle<Point>> obstacles)
    -> std::expected<std::vector<Point>, std::errc>
{
    // 1. Add start and end to vertex set
    // 2. Compute visibility graph edges from start/end
    // 3. Run Dijkstra (or A*) from start to end
    // 4. Return path vertices

    using dist_pair = std::pair<double, std::size_t>;
    std::priority_queue<dist_pair, std::vector<dist_pair>, std::greater<>> pq;
    std::unordered_map<std::size_t, double> dist;
    std::unordered_map<std::size_t, std::size_t> parent;

    // Dijkstra on implicitly-computed visibility (lazy edge generation)
    // speeds up queries in large environments

    std::println("Computing shortest path via visibility graph");
    return std::unexpected(std::errc::not_supported);
}

} // namespace geom::shortest_path
```

## 31.4 The Funnel Algorithm

For shortest paths inside a simple polygon (or through a sequence of triangles), the **funnel algorithm** runs in *O*(*n*) time. It maintains a "funnel" of candidate path vertices as it advances through the corridor.

```cpp
namespace geom::shortest_path {

template <point_like Point>
[[nodiscard]] auto funnel_algorithm(
    std::span<const Point> corridor) -> std::vector<Point>
{
    // Corridor: sequence of polygon vertices forming a channel
    // Maintain left and right chains of the funnel from source to current point
    // Advance: update apex when both chains converge

    std::vector<Point> path;
    std::size_t n = corridor.size();
    if (n < 2) return path;

    std::size_t apex = 0;
    std::size_t left = 1, right = 1;

    for (std::size_t i = 2; i < n; ++i) {
        const auto& p = corridor[i];
        // Update left/right funnel boundaries
        // Check if string becomes taut, update apex
    }

    return path;
}

} // namespace geom::shortest_path
```

## 31.5 A* Search on Grids

The A* algorithm with an admissible heuristic (Euclidean distance) computes shortest paths on grid graphs efficiently:

```cpp
namespace geom::shortest_path {

template <point_like Point>
struct grid_cell {
    int x, y;
    bool blocked = false;
};

template <point_like Point>
[[nodiscard]] auto astar_on_grid(
    grid_cell<Point> start, grid_cell<Point> goal,
    std::span<const grid_cell<Point>> grid, int width, int height)
    -> std::optional<std::vector<grid_cell<Point>>>
{
    struct node {
        int x, y;
        double g, f;
        bool operator>(const node& o) const { return f > o.f; }
    };

    auto heuristic = [&](int x, int y) {
        return std::sqrt(double((goal.x - x) * (goal.x - x) +
                                (goal.y - y) * (goal.y - y)));
    };

    std::priority_queue<node, std::vector<node>, std::greater<>> open;
    std::vector<std::vector<bool>> visited(height,
        std::vector<bool>(width, false));

    open.push({start.x, start.y, 0.0, heuristic(start.x, start.y)});

    while (!open.empty()) {
        auto [x, y, g, f] = open.top(); open.pop();
        if (visited[y][x]) continue;
        visited[y][x] = true;

        if (x == goal.x && y == goal.y)
            return std::vector<grid_cell<Point>>{}; // path reconstruction

        for (int dx : {-1, 0, 1}) {
            for (int dy : {-1, 0, 1}) {
                if (dx == 0 && dy == 0) continue;
                int nx = x + dx, ny = y + dy;
                if (nx < 0 || nx >= width || ny < 0 || ny >= height)
                    continue;
                if (visited[ny][nx]) continue;
                double ng = g + std::sqrt(double(dx*dx + dy*dy));
                open.push({nx, ny, ng, ng + heuristic(nx, ny)});
            }
        }
    }
    return std::nullopt;
}

} // namespace geom::shortest_path
```

## 31.6 Minimum Spanning Trees

The Euclidean minimum spanning tree (EMST) connects *n* points with minimum total edge length. It is a subgraph of the Delaunay triangulation:

```cpp
namespace geom::network {

template <point_like Point>
[[nodiscard]] auto euclidean_mst(std::span<const Point> points)
    -> std::vector<std::pair<std::size_t, std::size_t>>
{
    // 1. Compute Delaunay triangulation (O(n log n))
    // 2. Run Kruskal or Prim on Delaunay edges (O(n log n))
    // DT has O(n) edges, so total is O(n log n)
    // (vs O(n^2) for complete graph)

    struct edge {
        std::size_t a, b;
        double w;
        bool operator>(const edge& o) const { return w > o.w; }
    };

    // Priority queue of Delaunay edges
    std::priority_queue<edge, std::vector<edge>, std::greater<>> pq;

    // Union-find data structure
    std::vector<std::size_t> parent(points.size());
    std::iota(parent.begin(), parent.end(), 0);

    auto find = [&](this const auto& self, std::size_t x) -> std::size_t {
        return parent[x] == x ? x : (parent[x] = self(parent[x]));
    };
    auto unite = [&](std::size_t a, std::size_t b) {
        parent[find(a)] = find(b);
    };

    std::vector<std::pair<std::size_t, std::size_t>> mst_edges;
    while (!pq.empty() && mst_edges.size() < points.size() - 1) {
        auto [a, b, w] = pq.top(); pq.pop();
        if (find(a) != find(b)) {
            unite(a, b);
            mst_edges.emplace_back(a, b);
        }
    }

    std::println("EMST: {} edges from {} points", mst_edges.size(), points.size());
    return mst_edges;
}

} // namespace geom::network
```

## 31.7 Complexity Summary

| Problem | Complexity | Notes |
|---------|-----------|-------|
| Euclidean SP in simple polygon | *O*(*n*) | Funnel algorithm |
| Visibility graph construction | *O*(*n*²) | *O*(*n*² log *n*) with rotational sweep |
| SP via visibility graph | *O*(*n*²) | Dijkstra; *O*(*n*²) overall |
| A* on *n* grid cells | *O*(*n* log *n*) | With consistent heuristic |
| EMST | *O*(*n* log *n*) | Via Delaunay triangulation |

## References

1. Dijkstra, E. W. (1959). "A note on two problems in connexion with graphs." *Numerische Mathematik*, 1, 269-271.
2. Hart, P. E., Nilsson, N. J., & Raphael, B. (1968). "A formal basis for the heuristic determination of minimum cost paths." *IEEE Trans. SSC*, 4(2), 100-107.
3. Lee, D. T., & Preparata, F. P. (1984). "Euclidean shortest paths in the presence of rectilinear barriers." *Networks*, 14(3), 393-410.
4. Hershberger, J., & Snoeyink, J. (1994). "Computing minimum length paths of a given homotopy class." *Computational Geometry*, 4(2), 63-97.
5. Clarkson, K. L. (1987). "Approximation algorithms for shortest path motion planning." *Proc. 19th ACM STOC*, 56-65.
6. de Berg, M., et al. (2008). *Computational Geometry*, 3rd ed. Springer.
