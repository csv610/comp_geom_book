# Chapter 36: Computational Convexity

## 36.1 Introduction

Computational convexity studies the algorithmic aspects of convex sets, polytopes, and their properties. This chapter covers volume computation, support functions, Minkowski sums, and linear programming in the context of convex geometry.

## 36.2 Mathematical Background

A convex set *K* ⊂ ℝ^d satisfies: for all *x*, *y* ∈ *K* and *λ* ∈ [0, 1], *λx* + (1 − *λ*)*y* ∈ *K*. A **convex polytope** is the convex hull of a finite set of points (V-representation) or the intersection of half-spaces (H-representation).

**Minkowski sum**: *A* ⊕ *B* = {*a* + *b* | *a* ∈ *A*, *b* ∈ *B*}.

**Support function**: *h_K*(*u*) = sup{*u* · *x* | *x* ∈ *K*} fully characterizes a convex set.

## 36.3 Volume Computation

### 36.3.1 Triangulation-Based Volume

For a convex polytope in ℝ^d, the volume can be computed by triangulating the boundary and summing signed simplex volumes:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <vector>
#include <span>
#include <cmath>
#include <numeric>
#include <print>
#include <expected>
#include <ranges>
#include <array>

namespace geom::convex {

template <point_3d_like Point3>
[[nodiscard]] constexpr auto signed_volume(
    const Point3& a, const Point3& b,
    const Point3& c, const Point3& d) -> double
{
    // Volume of tetrahedron (a, b, c, d)
    auto abx = b.x() - a.x(), aby = b.y() - a.y(), abz = b.z() - a.z();
    auto acx = c.x() - a.x(), acy = c.y() - a.y(), acz = c.z() - a.z();
    auto adx = d.x() - a.x(), ady = d.y() - a.y(), adz = d.z() - a.z();

    // Triple product: (ab × ac) · ad / 6
    auto cross_x = aby * acz - abz * acy;
    auto cross_y = abz * acx - abx * acz;
    auto cross_z = abx * acy - aby * acx;

    return (cross_x * adx + cross_y * ady + cross_z * adz) / 6.0;
}

template <point_3d_like Point3>
[[nodiscard]] auto compute_volume(
    std::span<const Point3> polytope_vertices,
    std::span<const std::array<std::size_t, 3>> facets)
    -> double
{
    // Triangulate each facet from an interior point (or vertex 0)
    // Sum oriented tetrahedron volumes
    double volume = 0;
    const auto& ref = polytope_vertices[0];

    for (const auto& tri : facets) {
        const auto& a = polytope_vertices[tri[0]];
        const auto& b = polytope_vertices[tri[1]];
        const auto& c = polytope_vertices[tri[2]];
        volume += signed_volume(ref, a, b, c);
    }

    volume = std::abs(volume);
    std::println("Volume = {}", volume);
    return volume;
}

} // namespace geom::convex
```

### 36.3.2 Volume via Random Sampling

For high-dimensional convex bodies where triangulation is infeasible, volume can be estimated via Markov chain Monte Carlo (hit-and-run):

```cpp
namespace geom::convex {

template <point_like Point>
[[nodiscard]] auto estimate_volume_mc(
    std::span<const Point> polytope, // H-representation: Ax <= b
    std::size_t num_samples = 100000) -> double
{
    // Hit-and-run MCMC:
    // 1. Find a starting point inside the polytope
    // 2. For i = 1 to N:
    //    a. Pick a random direction
    //    b. Find intersection of ray with boundary
    //    c. Sample uniformly along chord
    //    d. Accept new point
    // 3. Estimate volume = initial_volume * (accepted / total)

    std::println("Estimating volume with {} samples", num_samples);
    return 0.0;
}

} // namespace geom::convex
```

## 36.4 Support Function and Minkowski Sum

```cpp
namespace geom::convex {

template <point_like Point>
[[nodiscard]] constexpr auto support_function(
    std::span<const Point> polytope,
    const Vector<typename Point::value_type>& direction)
    -> Point
{
    // Find the point in polytope that maximizes dot(direction, p)
    auto it = std::ranges::max_element(polytope, [&](const auto& a, const auto& b) {
        return dot(direction, a) < dot(direction, b);
    });
    return *it;
}

template <point_like Point>
[[nodiscard]] auto minkowski_sum(
    std::span<const Point> poly_a,
    std::span<const Point> poly_b)
    -> std::vector<Point>
{
    // For convex polygons in 2D, the Minkowski sum can be computed
    // by merging the angularly-sorted edge vectors (convolution).
    auto n = poly_a.size(), m = poly_b.size();
    std::vector<Point> result;
    result.reserve(n + m);

    std::size_t i = 0, j = 0;
    while (i < n || j < m) {
        // Take edge from A or B depending on angle
        auto angle_a = edge_angle(poly_a, i);
        auto angle_b = edge_angle(poly_b, j);
        if (angle_a < angle_b) {
            result.push_back(poly_a[(i + 1) % n] - poly_a[i]);
            ++i;
        } else {
            result.push_back(poly_b[(j + 1) % m] - poly_b[j]);
            ++j;
        }
    }

    // Prefix sum to get vertices
    for (std::size_t k = 1; k < result.size(); ++k)
        result[k] = result[k - 1] + result[k];

    std::println("Minkowski sum: {} x {} -> {} vertices", n, m, result.size());
    return result;
}

} // namespace geom::convex
```

## 36.5 Linear Programming

### 36.5.1 Seidel's Algorithm

Seidel's randomized algorithm solves LPs *d* variables and *n* constraints in expected *O*(*d*! *n*) time, which is *O*(*n*) for fixed dimension:

```cpp
namespace geom::convex {

template <floating_point T>
struct linear_program {
    std::vector<std::array<T, 3>> constraints; // a0*x + a1*y + a2*z <= b
    std::vector<T> rhs;
    std::array<T, 3> objective; // maximize c · x
};

template <floating_point T>
[[nodiscard]] auto seidel_lp(
    const linear_program<T>& lp) -> std::optional<std::array<T, 3>>
{
    // Seidel's algorithm (fixed dimension, typically d <= 5):
    // 1. Randomly permute constraints
    // 2. Recursively solve:
    //    LP(n) = if optimal for n-1 satisfies nth constraint
    //            then return same optimum
    //            else find optimum on the boundary of the nth constraint

    std::println("Solving LP with {} constraints", lp.constraints.size());
    return std::nullopt; // infeasible
}

} // namespace geom::convex
```

### 36.5.2 GJK Algorithm

The Gilbert–Johnson–Keerthi algorithm computes the minimum distance between two convex polytopes using the support function:

```cpp
namespace geom::convex {

template <point_like Point>
[[nodiscard]] auto gjk_distance(
    std::span<const Point> poly_a,
    std::span<const Point> poly_b) -> double
{
    // GJK iteratively refines a simplex in the Minkowski difference
    // toward the origin:
    // 1. Initialize simplex with a support point of A - B
    // 2. While simplex does not contain origin:
    //    a. Find the closest point on current simplex to origin
    //    b. Search support in direction from closest point toward origin
    //    c. Add to simplex (or conclude no intersection)
    // 3. Return distance = |closest_point|

    std::println("GJK distance query");
    return 0.0;
}

} // namespace geom::convex
```

## 36.6 Hyperplane Arrangements

The cells of a hyperplane arrangement correspond to distinct sign patterns of the *n* linear forms. The **zone theorem** states that the total complexity of cells intersecting a single hyperplane is *O*(*n*^(d−1)):

```cpp
namespace geom::convex {

template <floating_point T>
struct arrangement_stats {
    std::size_t n_hyperplanes;
    std::size_t d_dimensions;
    std::size_t n_cells;

    void print() const {
        std::println("Arrangement: {} hyperplanes in R^{}", n_hyperplanes, d_dimensions);
        std::println("Cells: {}", n_cells);
    }
};

} // namespace geom::convex
```

## 36.7 Complexity Summary

| Problem | Complexity | Method |
|---------|-----------|--------|
| Volume (polytope, fixed *d*) | *O*(*n*^(⌊*d*/2⌋)) | Triangulation + signed volumes |
| Volume (high-D, approx) | poly(*n*, 1/*ε*) | MCMC / hit-and-run |
| Minkowski sum (convex 2D) | *O*(*n* + *m*) | Edge convolution |
| LP (fixed *d*) | *O*(*n*) | Seidel's algorithm |
| GJK distance | *O*(log *n*) expected | Support-function queries |

## References

1. Seidel, R. (1991). "Small-dimensional linear programming and convex hulls made easy." *Discrete & Computational Geometry*, 6(1), 423-434.
2. Gilbert, E. G., Johnson, D. W., & Keerthi, S. S. (1988). "A fast procedure for computing the distance between complex objects in three-dimensional space." *IEEE Journal of Robotics and Automation*, 4(2), 193-203.
3. Dyer, M., Frieze, A., & Kannan, R. (1991). "A random polynomial-time algorithm for approximating the volume of convex bodies." *Journal of the ACM*, 38(1), 1-17.
4. Grünbaum, B. (2003). *Convex Polytopes*, 2nd ed. Springer.
5. Schneider, R. (2013). *Convex Bodies: The Brunn–Minkowski Theory*, 2nd ed. Cambridge University Press.
6. Matoušek, J. (2002). *Lectures on Discrete Geometry*. Springer.
