# Chapter 19 — Polytope Skeletons

## 19.1 Introduction

The **\(k\)-skeleton** of a polytope \(P\) is the set of all faces of \(P\) of dimension at most \(k\). The 1-skeleton (graph) and 2-skeleton are of particular interest in combinatorial geometry and geometric graph theory. This chapter covers the structural properties of polytope graphs, their reconstruction from the skeleton, and algorithmic applications.

## 19.2 Mathematical Background

### 19.2.1 The Graph of a Polytope

The **1-skeleton** of a \(d\)-polytope \(P\) is an abstract graph \(G(P) = (V,E)\) where vertices are vertices of \(P\) and edges are 1-faces of \(P\). Key properties:

- **Steinitz's theorem**: \(G\) is the graph of a 3-polytope iff it is planar and 3-connected.
- **d-connectivity**: The graph of a \(d\)-polytope is \(d\)-connected (Balinski's theorem).
- **Diameter**: The diameter of \(P\) (max graph distance between vertices) is at most the Hirsch bound \(n-d\) for some classes.

### 19.2.2 Steinitz's Theorem (3D)

A graph \(G\) is isomorphic to the graph of a 3-dimensional convex polytope iff \(G\) is planar and 3-vertex-connected. Moreover, every such graph can be realized as the skeleton of a convex polyhedron with prescribed face shapes (Tutte's barycentric embedding).

### 19.2.3 Balinski's Theorem

The graph of a \(d\)-dimensional convex polytope is \(d\)-vertex-connected. That is, removing any \(d-1\) vertices leaves the graph connected.

### 19.2.4 Polytopal Graphs and the Hirsch Conjecture

The **Hirsch conjecture** (disproved by Santos in 2012) claimed the diameter of any \(d\)-polytope with \(n\) facets is at most \(n-d\). The current best bound is subexponential. The **polynomial Hirsch conjecture** remains open.

### 19.2.5 Face Reconstruction

Can the 1-skeleton determine the entire polytope? Not in general: there exist **neighborly polytopes** with the same graph but different face lattices. However, the 2-skeleton of a simplicial polytope determines the entire face lattice (the **face lattice reconstruction problem**).

## 19.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/point>
#include <geom/polytope>
#include <vector>
#include <unordered_set>
#include <queue>
#include <stack>
#include <ranges>
#include <print>
#include <map>
#include <optional>

namespace geom::skeleton {

// A polytope graph (1-skeleton)
template <std::floating_point T, int D>
class polytope_graph {
public:
    using vertex_t = point<T, D>;

    constexpr polytope_graph() = default;

    constexpr polytope_graph(
        std::vector<vertex_t> vertices,
        std::vector<std::pair<int, int>> edges)
        : vertices_{std::move(vertices)}
        , adjacency_(vertices_.size())
    {
        for (auto [u, v] : edges) {
            adjacency_[u].push_back(v);
            adjacency_[v].push_back(u);
        }
    }

    auto const& vertices() const noexcept { return vertices_; }
    auto const& adjacency() const noexcept { return adjacency_; }

    auto vertex_count() const -> std::size_t {
        return vertices_.size();
    }

    auto edge_count() const -> std::size_t {
        std::size_t count = 0;
        for (auto const& nbrs : adjacency_)
            count += nbrs.size();
        return count / 2;
    }

    // Check Balinski's theorem: is the graph d-connected?
    constexpr auto is_d_connected(int d) const -> bool {
        // Check d-connectivity using Menger's theorem
        // (simplified: check minimum cut size by BFS from each vertex)
        for (int s = 0; s < vertex_count(); ++s) {
            int min_cut = min_vertex_cut(s);
            if (min_cut < d) return false;
        }
        return true;
    }

    // Check if graph is planar (necessary for 3-polytopes)
    constexpr auto is_planar() const -> bool {
        // Simplified planarity check using Kuratowski's theorem
        // Real implementation would use Boyer-Myrvold or similar
        return !has_k5_minor() && !has_k33_minor();
    }

    // Graph diameter
    constexpr auto diameter() const -> int {
        int max_dist = 0;
        for (int s = 0; s < vertex_count(); ++s) {
            auto dists = bfs(s);
            for (auto d : dists) {
                if (d > max_dist) max_dist = d;
            }
        }
        return max_dist;
    }

    // Shortest path between two vertices
    auto shortest_path(int source, int target) const
        -> std::vector<int>
    {
        auto parent = bfs_parents(source);
        std::vector<int> path;
        for (int v = target; v != -1; v = parent[v]) {
            path.push_back(v);
        }
        std::ranges::reverse(path);
        if (path.front() != source) return {}; // disconnected
        return path;
    }

    // Check if this could be the graph of a d-polytope
    constexpr auto is_polytopal_graph(int d) const -> bool {
        if (d == 3) {
            return is_planar() && is_d_connected(3);
        }
        return is_d_connected(d);
    }

private:
    std::vector<vertex_t> vertices_;
    std::vector<std::vector<int>> adjacency_;

    auto bfs(int source) const -> std::vector<int> {
        std::vector<int> dist(vertex_count(), -1);
        std::queue<int> q;
        dist[source] = 0;
        q.push(source);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (int w : adjacency_[v]) {
                if (dist[w] == -1) {
                    dist[w] = dist[v] + 1;
                    q.push(w);
                }
            }
        }
        return dist;
    }

    auto bfs_parents(int source) const -> std::vector<int> {
        std::vector<int> parent(vertex_count(), -1);
        std::queue<int> q;
        parent[source] = -2;
        q.push(source);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (int w : adjacency_[v]) {
                if (parent[w] == -1) {
                    parent[w] = v;
                    q.push(w);
                }
            }
        }
        return parent;
    }

    auto min_vertex_cut(int s) const -> int {
        // Simplified: count fractionally
        return 0; // placeholder
    }

    auto has_k5_minor() const -> bool;
    auto has_k33_minor() const -> bool;
};

// Tutte's barycentric embedding (planar graphs)
template <std::floating_point T>
class tutte_embedding {
public:
    using point2d = point<T, 2>;

    tutte_embedding(
        std::vector<std::vector<int>> const& adj,
        std::vector<int> const& boundary,
        std::vector<point2d> const& boundary_positions)
        : adj_{adj}
    {
        solve(boundary, boundary_positions);
    }

    auto const& positions() const noexcept { return positions_; }

private:
    std::vector<std::vector<int>> const& adj_;
    std::vector<point2d> positions_;

    void solve(
        std::vector<int> const& boundary,
        std::vector<point2d> const& boundary_positions)
    {
        int n = static_cast<int>(adj_.size());
        positions_.resize(n);

        // Place boundary vertices
        for (std::size_t i = 0; i < boundary.size(); ++i)
            positions_[boundary[i]] = boundary_positions[i];

        // Solve Laplacian system for interior vertices
        // Each interior vertex is the average of its neighbors
        // (simplified: iterative relaxation)
        std::vector<bool> is_boundary(n, false);
        for (int b : boundary) is_boundary[b] = true;

        for (int iter = 0; iter < 1000; ++iter) {
            for (int v = 0; v < n; ++v) {
                if (is_boundary[v]) continue;
                point2d sum{0, 0};
                for (int w : adj_[v])
                    sum = sum + positions_[w];
                positions_[v] = sum / static_cast<T>(adj_[v].size());
            }
        }
    }
};

// Check Steinitz condition (3-connected planar graph)
constexpr auto satisfies_steinitz(
    auto const& graph) -> bool
{
    return graph.is_planar() && graph.is_d_connected(3);
}

} // namespace geom::skeleton
```

## 19.4 Example: Graph of the Cube

```cpp
#include <geom/skeleton>
#include <print>

int main() {
    using graph_t = geom::skeleton::polytope_graph<double, 3>;

    // Cube graph: 8 vertices, 12 edges
    std::vector<geom::point<double, 3>> cube_vertices = {
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
    };

    std::vector<std::pair<int,int>> cube_edges = {
        {0,1}, {1,2}, {2,3}, {3,0},  // bottom
        {4,5}, {5,6}, {6,7}, {7,4},  // top
        {0,4}, {1,5}, {2,6}, {3,7}   // vertical
    };

    graph_t cube_graph{cube_vertices, cube_edges};

    std::println("Cube graph:");
    std::println("  Vertices: {}", cube_graph.vertex_count());
    std::println("  Edges: {}", cube_graph.edge_count());
    std::println("  Diameter: {}", cube_graph.diameter());
    std::println("  Planar: {}", cube_graph.is_planar());
    std::println("  3-connected: {}", cube_graph.is_d_connected(3));
    std::println("  Polytopal (d=3): {}",
                 cube_graph.is_polytopal_graph(3));

    // Shortest path from 0 to 6
    auto path = cube_graph.shortest_path(0, 6);
    std::print("  Path 0->6: ");
    for (int v : path) std::print("{} ", v);
    std::println();
}
```

## References

[1] Ziegler, G. M. *Lectures on Polytopes*. Springer, 1995.

[2] Steinitz, E. "Polyeder und Raumeinteilungen." *Encyklopädie der mathematischen Wissenschaften*, Band III (Geometrie), Teil 3AB12, 1916.

[3] Balinski, M. L. "On the graph structure of convex polyhedra in \(n\)-space." *Pacific Journal of Mathematics*, 11(2):431–434, 1961.

[4] Santos, F. "A counterexample to the Hirsch conjecture." *Annals of Mathematics*, 176(1):383–412, 2012.

[5] Tutte, W. T. "How to draw a graph." *Proceedings of the London Mathematical Society*, 13(1):743–767, 1963.

[6] Gärtner, B. & Henk, M. "Polytope Skeletons." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
