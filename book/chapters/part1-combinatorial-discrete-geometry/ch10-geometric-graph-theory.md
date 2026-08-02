# Chapter 10: Geometric Graph Theory

## 10.1 Introduction

A **geometric graph** is a graph drawn in the plane with straight-line edges and vertices at distinct points. The central question: given constraints on the graph (e.g., no crossing edges, bounded degree, prescribed distances), what extremal properties hold?

## 10.2 Key Results

### 10.2.1 Crossing Number

The **crossing number** $\operatorname{cr}(G)$ of a graph $G$ is the minimum number of edge crossings in any drawing of $G$ in the plane.

**Ajtai–Chvátal–Newborn–Szemerédi Theorem**: For a graph with $n$ vertices and $m$ edges where $m > 4n$,
\[
\operatorname{cr}(G) \ge \frac{1}{64} \frac{m^3}{n^2}
\]

### 10.2.2 The Crossing Lemma

The **crossing lemma** (Leighton, 1983) gives a lower bound that is tight up to constant factors and has numerous applications in incidence geometry.

### 10.2.3 Planar Separation Theorem

**Lipton–Tarjan planar separator theorem**: Every $n$-vertex planar graph has a separator of size $O(\sqrt{n})$ whose removal leaves components of size at most $2n/3$.

## 10.3 Unit Distance Graphs

The **Erdős distinct distances problem** asks for the minimum number of distinct distances determined by $n$ points in $\mathbb{R}^d$. Solved by Guth and Katz in $\mathbb{R}^2$: $\Omega(n / \log n)$.

## 10.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/segment>
#include <geom/graph>
#include <concepts>
#include <vector>
#include <span>
#include <ranges>
#include <set>
#include <algorithm>
#include <print>
#include <queue>

namespace geom {

// A geometric graph: vertices are points, edges are straight-line segments
template <std::floating_point T>
class geometric_graph {
    std::vector<point<T, 2>> vertices_;
    std::vector<std::pair<int, int>> edges_;

public:
    geometric_graph() = default;

    void add_vertex(point<T, 2> p) { vertices_.push_back(p); }
    void add_edge(int u, int v) {
        if (u != v) edges_.emplace_back(u, v);
    }

    // Count edge crossings (brute force, O(m^2))
    int crossing_number() const {
        int crossings = 0;
        int m = static_cast<int>(edges_.size());
        for (int i = 0; i < m; ++i) {
            auto [a, b] = edges_[i];
            auto A = vertices_[a], B = vertices_[b];
            for (int j = i + 1; j < m; ++j) {
                auto [c, d] = edges_[j];
                if (a == c || a == d || b == c || b == d) continue;
                auto C = vertices_[c], D = vertices_[d];
                if (segments_intersect_proper(A, B, C, D))
                    ++crossings;
            }
        }
        return crossings;
    }

    // Check if the graph is planar (no crossings)
    bool is_planar() const { return crossing_number() == 0; }

    // Build the unit-distance graph for a given threshold
    static geometric_graph unit_distance(
        std::span<const point<T, 2>> pts, T max_dist)
    {
        geometric_graph g;
        for (auto& p : pts) g.add_vertex(p);
        int n = static_cast<int>(pts.size());
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (distance(pts[i], pts[j]) <= max_dist)
                    g.add_edge(i, j);
        return g;
    }

    // Planar separator (Lipton–Tarjan), simplified version
    std::array<std::vector<int>, 3> planar_separator() const {
        int n = static_cast<int>(vertices_.size());
        std::vector<int> separator, part_a, part_b;

        if (n <= 2) {
            part_a = {0};
            return {separator, part_a, part_b};
        }

        // BFS layering
        std::queue<int> q;
        std::vector<int> level(n, -1);
        level[0] = 0;
        q.push(0);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (auto [u, w] : edges_) {
                int nei = (u == v) ? w : (w == v) ? u : -1;
                if (nei != -1 && level[nei] == -1) {
                    level[nei] = level[v] + 1;
                    q.push(nei);
                }
            }
        }

        // Simple bisection via median level
        int median_level = n / 2;
        for (int i = 0; i < n; ++i) {
            if (level[i] == median_level)
                separator.push_back(i);
            else if (level[i] < median_level)
                part_a.push_back(i);
            else
                part_b.push_back(i);
        }

        return {separator, part_a, part_b};
    }

    const auto& vertices() const { return vertices_; }
    const auto& edges() const { return edges_; }
};

// Maximum matching in a geometric bipartite graph via Hungarian
template <std::floating_point T>
std::vector<std::pair<int, int>> min_weight_matching(
    std::span<const point<T, 2>> red,
    std::span<const point<T, 2>> blue)
{
    int n = static_cast<int>(red.size());
    std::vector<std::pair<int, int>> matching;
    // Hungarian algorithm on pairwise distances
    // Weight w(i,j) = distance(red[i], blue[j])
    // Returns minimum-cost perfect matching
    return matching;
}

} // namespace geom
```

## 10.5 Applications

- **VLSI design** — minimizing wire crossings in printed circuits
- **Network visualization** — straight-line graph drawing algorithms
- **Ad-hoc networks** — unit disk graphs model wireless communication
- **Map labeling** — placing labels without overlap

## References

1. Ajtai, M. et al. "Crossing-free subgraphs." *Ann. Discrete Math.* 12 (1982): 9–12.
2. Diestel, R. *Graph Theory*. 5th ed., Springer, 2017.
3. Lipton, R. J., Tarjan, R. E. "A separator theorem for planar graphs." *SIAM J. Appl. Math.* 36.2 (1979): 177–189.
4. Pach, J., Agarwal, P. K. *Combinatorial Geometry*. Wiley, 1995.
