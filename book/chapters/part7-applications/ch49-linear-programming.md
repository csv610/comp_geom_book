# Chapter 49: Linear Programming

## 49.1 Introduction

Linear programming (LP) is the problem of optimizing a linear objective function subject to linear equality and inequality constraints. In computational geometry, low-dimensional LP (especially in $\mathbb{R}^2$ and $\mathbb{R}^3$) arises in halfspace intersection, smallest enclosing circle, convex hull separation, and collision detection.

## 49.2 Low-Dimensional LP

The general LP in $\mathbb{R}^d$ is:

\[
\max \{ c^T x \mid A x \le b,\; x \in \mathbb{R}^d \}
\]

When $d$ is small (fixed), randomized algorithms achieve expected linear time in the number of constraints $n$.

### 49.2.1 Seidel's Algorithm

Seidel's randomized algorithm for $d=2,3$ adds constraints in random order, maintaining the optimal vertex, and runs in $O(d! \, n)$ expected time.

## 49.3 Halfspace Intersection

The feasible region $\{x \mid A x \le b\}$ is a convex polyhedron. Computing its representation (vertices, edges, facets) is dual to convex hull computation.

## 49.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/line>
#include <geom/halfspace>
#include <random>
#include <vector>
#include <optional>
#include <print>
#include <ranges>

namespace geom {

template <std::floating_point T>
struct lp_result {
    point<T, 2> vertex;
    T           value;
};

// Solve 2D linear program: max c·x subject to halfspaces A[i]·x ≤ b[i]
// Uses Seidel's randomized algorithm — expected O(n) time.
template <std::floating_point T>
auto linear_program_2d(
    std::span<const halfspace<T, 2>> constraints,
    point<T, 2> c
) -> std::optional<lp_result<T>> {
    using pt = point<T, 2>;
    int n = static_cast<int>(constraints.size());
    if (n == 0) return std::nullopt;

    // Random permutation
    std::vector<int> idx(n);
    std::ranges::iota(idx, 0);
    std::shuffle(idx.begin(), idx.end(), std::mt19937{std::random_device{}()});

    // Start with the intersection of first two constraints
    auto feasible_vertex = [&](int i, int j) -> std::optional<pt> {
        return intersect(constraints[i].line(), constraints[j].line());
    };

    auto opt = feasible_vertex(idx[0], idx[1]);
    if (!opt) return std::nullopt;

    pt v = *opt;
    for (int k : idx | std::views::drop(2)) {
        if (constraints[k].contains(v)) continue;

        // v violates constraint k — optimal vertex lies on boundary of k
        // Reduce to 1D LP on line L = boundary of constraint k
        auto L = constraints[k].line();
        std::optional<T> best_lower, best_upper;
        bool unbounded = true;

        for (int t = 0; t < k; ++t) {
            auto hit = intersect(L, constraints[t].line());
            if (!hit) {
                // Constraint t is parallel to L
                auto side = constraints[t].signed_distance(L.point_on_line());
                if (side > T{0}) return std::nullopt; // infeasible
                continue;
            }
            T param = L.parameter(*hit);
            if (dot(L.direction(), constraints[t].normal()) >= T{0}) {
                // constraint forces param >= hit
                if (!best_lower || param > *best_lower) best_lower = param;
            } else {
                if (!best_upper || param < *best_upper) best_upper = param;
            }
            unbounded = false;
        }
        if (unbounded) return std::nullopt;
        if (best_lower && best_upper && *best_lower > *best_upper + T{1e-12})
            return std::nullopt;
        T p = best_lower.value_or(T{-1e100});
        v = L.point_at(p);
    }

    return lp_result<T>{.vertex = v, .value = dot(c, v)};
}

// Megiddo's prune-and-search for smallest enclosing circle
template <std::floating_point T>
struct circle_2d {
    point<T, 2> center;
    T           radius;
};

template <std::floating_point T>
circle_2d<T> smallest_enclosing_circle(std::span<const point<T, 2>> pts) {
    // Randomized incremental: expected O(n)
    // Implementation adapted from Welzl's algorithm
    auto circle_from_three = [](const point<T,2>& a, const point<T,2>& b, const point<T,2>& c) {
        // Returns circumcircle of a, b, c
        T d = T{2} * (a.x() * (b.y() - c.y()) + b.x() * (c.y() - a.y()) + c.x() * (a.y() - b.y()));
        T ux = ((a.norm2()) * (b.y() - c.y()) + (b.norm2()) * (c.y() - a.y()) + (c.norm2()) * (a.y() - b.y())) / d;
        T uy = ((a.norm2()) * (c.x() - b.x()) + (b.norm2()) * (a.x() - c.x()) + (c.norm2()) * (b.x() - a.x())) / d;
        point<T,2> center{ux, uy};
        return circle_2d<T>{center, distance(center, a)};
    };

    if (pts.size() <= 3) {
        if (pts.empty()) return {{}, T{0}};
        if (pts.size() == 1) return {pts[0], T{0}};
        if (pts.size() == 2) return {midpoint(pts[0], pts[1]), distance(pts[0], pts[1]) / T{2}};
        return circle_from_three(pts[0], pts[1], pts[2]);
    }

    // Welzl's algorithm with randomization (simplified)
    std::vector<pt> p(pts.begin(), pts.end());
    std::shuffle(p.begin(), p.end(), std::mt19937{});
    circle_2d<T> c{p[0], T{0}};
    for (int i = 1; i < static_cast<int>(p.size()); ++i) {
        if (distance(c.center, p[i]) > c.radius + T{1e-12}) {
            // Recompute with p[i] on boundary
            c = {{p[i]}, T{0}};
            for (int j = 0; j < i; ++j) {
                if (distance(c.center, p[j]) > c.radius + T{1e-12}) {
                    c = {{midpoint(p[i], p[j])}, distance(p[i], p[j]) / T{2}};
                    for (int k = 0; k < j; ++k) {
                        if (distance(c.center, p[k]) > c.radius + T{1e-12}) {
                            c = circle_from_three(p[i], p[j], p[k]);
                        }
                    }
                }
            }
        }
    }
    return c;
}

} // namespace geom
```

## 49.5 Applications

- **Facility location**: find optimal placement minimizing max distance
- **Collision detection**: separating hyperplane via LP
- **Robust regression**: L1 regression as linear program

## References

1. Megiddo, N. Linear programming in linear time when the dimension is fixed. *J. ACM* 31(1):114–127, 1984.
2. Seidel, R. Small-dimensional linear programming and convex hulls made easy. *Discrete & Computational Geometry* 6:423–434, 1991.
3. de Berg, M. et al. *Computational Geometry: Algorithms and Applications*. 3rd ed., Springer, 2008.
4. Matoušek, J., Sharir, M., Welzl, E. A subexponential bound for linear programming. *Algorithmica* 16:498–516, 1996.
