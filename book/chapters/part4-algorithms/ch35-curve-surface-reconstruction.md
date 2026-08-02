# Chapter 35: Curve and Surface Reconstruction

## 35.1 Introduction

Surface reconstruction from unorganized point samples is a central problem in 3D scanning, reverse engineering, and scientific visualization. This chapter covers algorithms that reconstruct curves (2D) and surfaces (3D) from point sets, with theoretical guarantees.

## 35.2 Mathematical Background

Given a set *S* = {*p₁*, …, *pₙ*} ⊂ ℝ^d sampled from an unknown surface *M*, the reconstruction problem is to produce a representation (mesh, implicit function) that approximates *M*. The **sampling condition** (Amenta–Bern) requires the sampling density to be inversely proportional to the local feature size:

**Local feature size** LFS(*x*) = distance from *x* to the medial axis of *M*.

A point set is an *ε*-sample if every point on *M* has a sample within distance *ε* · LFS(*x*).

## 35.3 The Crust Algorithm

The crust algorithm reconstructs a curve in 2D (or surface in 3D) from an *ε*-sample:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <vector>
#include <span>
#include <algorithm>
#include <ranges>
#include <expected>
#include <print>
#include <cmath>
#include <unordered_set>

namespace geom::reconstruction {

template <point_like Point>
[[nodiscard]] auto compute_crust(
    std::span<const Point> samples) -> std::vector<std::pair<std::size_t, std::size_t>>
{
    // Crust algorithm (Amenta, Bern, Kamvysselis):
    // 1. Compute Voronoi diagram of S
    // 2. For each sample p, find its farthest Voronoi vertex v_p (pole)
    // 3. Add poles to the sample set (S' = S ∪ {poles})
    // 4. Compute Delaunay triangulation of S'
    // 5. Keep Delaunay edges whose endpoints are both in S

    std::vector<std::pair<std::size_t, std::size_t>> crust_edges;

    // For 2D, these steps produce a polygonal reconstruction
    // that is homeomorphic to the original curve for epsilon-samples.

    std::println("Crust reconstruction from {} samples", samples.size());
    return crust_edges;
}

} // namespace geom::reconstruction
```

### 35.3.1 Cocone Algorithm

The Cocone algorithm improves on the crust by filtering Delaunay triangles whose dual Voronoi edges are nearly perpendicular to the estimated surface normal:

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
struct cocone_triangle {
    std::array<std::size_t, 3> vertices;
    bool on_surface = false;
};

template <point_3d_like Point3>
[[nodiscard]] auto cocone_reconstruction(
    std::span<const Point3> samples) -> std::vector<cocone_triangle<Point3>>
{
    // Cocone algorithm:
    // 1. Compute Delaunay triangulation of S (tetrahedralization)
    // 2. For each sample, estimate normal via covariance of neighbors
    // 3. For each Delaunay tetrahedron, check cocone condition:
    //    The circumscribed sphere should be "large" and the triangle
    //    should have its dual Voronoi edge within a cocone of the normal
    // 4. Extract candidate surface triangles

    std::vector<cocone_triangle<Point3>> surface;
    std::println("Cocone reconstruction: {} samples -> {} triangles",
                 samples.size(), surface.size());
    return surface;
}

} // namespace geom::reconstruction
```

## 35.4 Moving Least Squares (MLS)

MLS defines the surface implicitly as the stationary set of a projection operator. It does not require a fixed topology:

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
class mls_surface {
public:
    using T = typename Point3::value_type;

    explicit mls_surface(std::span<const Point3> samples,
                         double radius = 0.1)
        : samples_(samples.begin(), samples.end()), radius_(radius) {}

    [[nodiscard]] auto project(const Point3& p) const -> Point3 {
        // 1. Find neighbors within radius
        // 2. Fit a polynomial (typically quadratic) to the neighborhood
        //    via weighted least squares (weight = Gaussian of distance)
        // 3. Project p onto the fitted surface

        auto weighted_distance = [&](const Point3& q) {
            auto dx = p.x() - q.x(), dy = p.y() - q.y(), dz = p.z() - q.z();
            auto d2 = dx*dx + dy*dy + dz*dz;
            return std::exp(-d2 / (radius_ * radius_));
        };

        // Compute weighted centroid and covariance
        T w_sum = 0;
        Point3 centroid{};
        for (const auto& q : samples_) {
            auto w = weighted_distance(q);
            w_sum += w;
            centroid = {centroid.x() + w * q.x(),
                        centroid.y() + w * q.y(),
                        centroid.z() + w * q.z()};
        }
        centroid = {centroid.x() / w_sum, centroid.y() / w_sum, centroid.z() / w_sum};

        // Fit plane through centroid (PCA of weighted covariance)
        // Project p onto plane + polynomial correction
        return centroid; // simplified projection
    }

    [[nodiscard]] auto evaluate(const Point3& p) const -> T {
        // Signed distance from point p to MLS surface
        // Used for visualization via marching cubes
        auto proj = project(p);
        auto dx = p.x() - proj.x(), dy = p.y() - proj.y(), dz = p.z() - proj.z();
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    }

private:
    std::vector<Point3> samples_;
    double radius_;
};

} // namespace geom::reconstruction
```

## 35.5 Poisson Surface Reconstruction

Poisson reconstruction casts surface reconstruction as solving for an indicator function whose gradient best matches the oriented point normals:

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
struct oriented_point {
    Point3 position;
    Vector3 normal;
};

template <point_3d_like Point3>
[[nodiscard]] auto poisson_reconstruction(
    std::span<const oriented_point<Point3>> points,
    int grid_depth = 8) -> std::vector<Point3>
{
    // 1. Build adaptive octree from input points
    // 2. Define indicator function chi on grid:
    //    grad(chi) ≈ V (vector field from normals)
    // 3. Solve Poisson equation: Δ(chi) = div(V)
    //    Using multigrid solver on the octree
    // 4. Extract isosurface via marching cubes

    // The Poisson equation is discretized on the octree:
    //   sum_i <F_i, grad(chi)> = sum_i <F_i, V>
    // where F_i are trilinear basis functions

    int grid_size = 1 << grid_depth;
    std::println("Poisson reconstruction: {} points, grid {}^3",
                 points.size(), grid_size);

    // Marching cubes extraction
    return {};
}

} // namespace geom::reconstruction
```

## 35.6 Ball Pivoting

The ball pivoting algorithm is a surface reconstruction method that "grows" a triangulated surface by rolling a ball of radius *r* over the point set:

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
[[nodiscard]] auto ball_pivoting(
    std::span<const Point3> points,
    double ball_radius) -> std::array<std::size_t, 3>
{
    // 1. Find seed triangle (three points within ball_radius of each other,
    //    whose circumscribed ball contains no other points)
    // 2. For each boundary edge (a, b), find point c such that:
    //    - ball through a, b, c has radius <= ball_radius
    //    - c is on the correct side of the edge
    // 3. Add triangle (a, b, c), update boundary
    // 4. Repeat until no more edges can be expanded

    // BPA handles unorganized points; the ball radius controls detail

    std::println("Ball pivoting: ball radius = {}", ball_radius);
    return {0, 0, 0}; // seed triangle
}

} // namespace geom::reconstruction
```

## 35.7 Theoretical Guarantees

| Algorithm | Sampling Condition | Guarantee |
|-----------|-------------------|-----------|
| Crust (2D) | *ε*-sample, *ε* < 0.25 | Homeomorphic reconstruction |
| Cocone (3D) | *ε*-sample, *ε* < 0.06 | Homeomorphic to smooth surface |
| MLS | Adaptive | Smooth approximation |
| Poisson | Adaptive | Watertight, handles noise |

## References

1. Amenta, N., Bern, M., & Kamvysselis, M. (1998). "A new Voronoi-based surface reconstruction algorithm." *Proc. ACM SIGGRAPH*, 415-422.
2. Amenta, N., Choi, S., Dey, T. K., & Leekha, N. (2000). "A simple algorithm for homeomorphic surface reconstruction." *Proc. 16th ACM SoCG*, 213-222.
3. Dey, T. K. (2007). *Curve and Surface Reconstruction: Algorithms with Mathematical Analysis*. Cambridge University Press.
4. Alexa, M., Behr, J., Cohen-Or, D., Fleishman, S., Levin, D., & Silva, C. T. (2003). "Computing and rendering point set surfaces." *IEEE TVCG*, 9(1), 3-15.
5. Kazhdan, M., Bolitho, M., & Hoppe, H. (2006). "Poisson surface reconstruction." *Proc. 4th Eurographics Symposium on Geometry Processing*, 61-70.
6. Bernardini, F., Mittleman, J., Rushmeier, H., Silva, C., & Taubin, G. (1999). "The ball-pivoting algorithm for surface reconstruction." *IEEE TVCG*, 5(4), 349-359.
