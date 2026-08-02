# Chapter 55: Graph Drawing

## 55.1 Introduction

Graph drawing maps abstract graphs to geometric layouts in $\mathbb{R}^2$ or $\mathbb{R}^3$ for visualization. The goals are to minimize edge crossings, respect symmetry, and satisfy aesthetic criteria. Key results from computational geometry include planarity testing, straight-line embeddings, and force-directed algorithms.

## 55.2 Planarity and Straight-Line Embeddings

**Fáry's theorem** states that every planar graph has a straight-line embedding. The Tutte embedding places vertices at a convex position and solves a linear system for interior vertices:

\[
p_v = \frac{1}{\deg(v)} \sum_{u \sim v} p_u
\]

## 55.3 Force-Directed Layout

Force-directed methods model vertices as charged particles (repulsion) and edges as springs (attraction). The equilibrium placement minimizes the energy:

\[
E = \sum_{(u,v) \in E} k_e \|p_u - p_v\|^2 + \sum_{u \neq v} \frac{k_r}{\|p_u - p_v\|}
\]

## 55.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/segment>
#include <geom/polygon>
#include <vector>
#include <array>
#include <queue>
#include <print>
#include <ranges>
#include <random>
#include <algorithm>
#include <cmath>
#include <numeric>

namespace geom {

// Planarity testing via cycle-based approach (simplified)
// Uses Kuratowski's theorem: a graph is planar iff it contains no K_5 or K_{3,3} subdivision
// Real implementations use the Hopcroft–Tarjan algorithm.

// Tutte embedding for planar 3-connected graphs
template <std::floating_point T>
class tutte_embedding {
    using pt = point<T, 2>;

    struct graph {
        int n;
        std::vector<std::vector<int>> adj;
    };

public:
    static std::vector<pt> embed(const graph& g) {
        int n = g.n;
        if (n == 0) return {};

        // Identify outer face by finding a cycle (simplified)
        // Place outer vertices on a convex polygon
        std::vector<pt> layout(n);
        std::vector<bool> on_boundary(n, false);

        // Simplified: assume first 3+ vertices form outer face
        int outer_count = std::min(3, n);
        for (int i = 0; i < outer_count; ++i) {
            T angle = T{2} * std::numbers::pi_v<T> * T(i) / T(outer_count);
            layout[i] = {std::cos(angle) * T{10}, std::sin(angle) * T{10}};
            on_boundary[i] = true;
        }

        // Build linear system for interior vertices
        // x_v = (1/deg(v)) * sum_{u~v} x_u
        // This is: deg(v) * x_v - sum_{u~v, interior} x_u = sum_{u~v, boundary} x_u
        std::vector<std::vector<T>> A(n, std::vector<T>(n, T{0}));
        std::vector<T> bx(n, T{0}), by(n, T{0});

        // Build adjacency matrix
        for (int v = outer_count; v < n; ++v) {
            if (on_boundary[v]) continue;
            A[v][v] = T(1);
            T deg = static_cast<T>(g.adj[v].size());
            for (int u : g.adj[v]) {
                if (on_boundary[u]) {
                    // Move boundary term to RHS
                    bx[v] += layout[u].x() / deg;
                    by[v] += layout[u].y() / deg;
                } else {
                    A[v][u] -= T{1} / deg;
                }
            }
        }

        // Gaussian elimination (simplified — assumes well-structured system)
        for (int i = outer_count; i < n; ++i) {
            // Pivot
            for (int j = i + 1; j < n; ++j) {
                if (std::abs(A[j][i]) > std::abs(A[i][i])) {
                    std::swap(A[i], A[j]);
                    std::swap(bx[i], bx[j]);
                    std::swap(by[i], by[j]);
                }
            }
            T pivot = A[i][i];
            if (std::abs(pivot) < T{1e-15}) continue;
            for (int j = i + 1; j < n; ++j) {
                T factor = A[j][i] / pivot;
                for (int k = i; k < n; ++k)
                    A[j][k] -= factor * A[i][k];
                bx[j] -= factor * bx[i];
                by[j] -= factor * by[i];
            }
        }

        // Back substitution
        for (int i = n - 1; i >= outer_count; --i) {
            T x = bx[i], y = by[i];
            for (int j = i + 1; j < n; ++j) {
                x -= A[i][j] * layout[j].x();
                y -= A[i][j] * layout[j].y();
            }
            layout[i] = {x / A[i][i], y / A[i][i]};
        }

        return layout;
    }
};

// Force-directed layout: Fruchterman–Reingold
template <std::floating_point T>
class force_directed_layout {
    using pt = point<T, 2>;

    int n_;
    std::vector<std::vector<int>> adj_;
    std::vector<pt> positions_;
    T k_;  // optimal distance
    T area_;

public:
    force_directed_layout(
        int n,
        std::vector<std::vector<int>> adj,
        T width = T{100}, T height = T{100}
    ) : n_(n), adj_(std::move(adj)), area_(width * height) {
        k_ = std::sqrt(area_ / static_cast<T>(n_));

        // Random initial positions
        std::mt19937 rng{42};
        std::uniform_real_distribution<T> dist_x(-width/T{2}, width/T{2});
        std::uniform_real_distribution<T> dist_y(-height/T{2}, height/T{2});
        for (int i = 0; i < n_; ++i)
            positions_.push_back({dist_x(rng), dist_y(rng)});
    }

    void iterate(int steps = 100) {
        T temperature = area_ / T{10} * k_;
        T dt = temperature / T(steps);

        for (int s = 0; s < steps; ++s) {
            std::vector<vec<T, 2>> forces(n_, {T{0}, T{0}});

            // Repulsive forces: all pairs
            for (int i = 0; i < n_; ++i) {
                for (int j = i + 1; j < n_; ++j) {
                    vec<T, 2> delta = positions_[i] - positions_[j];
                    T dist = length(delta) + T{1e-10};
                    vec<T, 2> f = delta / dist * (k_ * k_ / dist);
                    forces[i] += f;
                    forces[j] -= f;
                }
            }

            // Attractive forces: edges only
            for (int u = 0; u < n_; ++u) {
                for (int v : adj_[u]) {
                    if (u >= v) continue;
                    vec<T, 2> delta = positions_[u] - positions_[v];
                    T dist = length(delta) + T{1e-10};
                    vec<T, 2> f = delta * (dist * dist / k_);
                    forces[u] -= f;
                    forces[v] += f;
                }
            }

            // Apply forces with cooling
            for (int i = 0; i < n_; ++i) {
                T force_len = length(forces[i]);
                if (force_len > T{0}) {
                    forces[i] = forces[i] / force_len *
                        std::min(force_len, temperature);
                }
                positions_[i] += forces[i];
            }
            temperature -= dt;
        }
    }

    std::span<const pt> positions() const { return positions_; }
};

// Edge crossing detection for layout quality
template <std::floating_point T>
int count_crossings(std::span<const point<T, 2>> positions,
                    std::span<const std::pair<int, int>> edges) {
    int crossings = 0;
    int m = static_cast<int>(edges.size());
    for (int i = 0; i < m; ++i) {
        segment<T, 2> s1{positions[edges[i].first], positions[edges[i].second]};
        for (int j = i + 1; j < m; ++j) {
            segment<T, 2> s2{positions[edges[j].first], positions[edges[j].second]};
            if (s1.intersects_proper(s2)) ++crossings;
        }
    }
    return crossings;
}

// Planar straight-line embedding for trees (radial layout)
template <std::floating_point T>
std::vector<point<T, 2>> radial_tree_layout(
    std::span<const std::vector<int>> children,
    int root = 0
) {
    int n = static_cast<int>(children.size());
    std::vector<point<T, 2>> positions(n);
    if (n == 0) return positions;

    // Compute subtree sizes
    std::vector<int> size(n, 1);
    auto dfs_size = [&](auto&& self, int v) -> void {
        for (int c : children[v]) {
            self(self, c);
            size[v] += size[c];
        }
    };
    dfs_size(dfs_size, root);

    // Assign angles proportional to subtree size
    auto dfs_layout = [&](auto&& self, int v, T angle_start, T angle_end, T radius) -> void {
        T mid = (angle_start + angle_end) / T{2};
        positions[v] = point<T, 2>{
            radius * std::cos(mid),
            radius * std::sin(mid)
        };

        T total_children = static_cast<T>(size[v] - 1);
        T child_start = angle_start;

        for (int c : children[v]) {
            T child_span = (angle_end - angle_start) *
                           static_cast<T>(size[c]) / (total_children + T{1e-10});
            self(self, c, child_start, child_start + child_span, radius + T{2});
            child_start += child_span;
        }
    };
    dfs_layout(dfs_layout, root, T{0}, T{2} * std::numbers::pi_v<T>, T{0});

    return positions;
}

} // namespace geom
```

## 55.5 Applications

- **Social networks**: community visualization
- **Software diagrams**: class and dependency graphs
- **Bioinformatics**: phylogenetic trees and pathway maps

## References

1. Di Battista, G. et al. *Graph Drawing: Algorithms for the Visualization of Graphs*. Prentice Hall, 1999.
2. Fruchterman, T. M. J., Reingold, E. M. Graph drawing by force-directed placement. *Software: Practice and Experience* 21(11):1129–1164, 1991.
3. Tutte, W. T. How to draw a graph. *Proc. London Math. Society* 13(3):743–767, 1963.
4. Kaufmann, M., Wagner, D. (eds.). *Drawing Graphs: Methods and Models*. LNCS 2025, Springer, 2001.
