# Chapter 34: Geometric Reconstruction

## 34.1 Introduction

Geometric reconstruction recovers shape, pose, or structure from incomplete or noisy measurements. Applications include 3D scanning, medical imaging, robotic perception, and object recognition. This chapter covers point set registration, Procrustes analysis, and reconstruction from range data.

## 34.2 Mathematical Background

**Point set registration** finds the optimal rigid transformation (rotation + translation) aligning two point sets *P* and *Q*:

argmin_{*R*, *t*} Σᵢ ‖*R* *pᵢ* + *t* − *qᵢ*‖²

For known correspondences, the **closed-form solution** uses the singular value decomposition (SVD) of the cross-covariance matrix.

## 34.3 Iterative Closest Point (ICP)

The ICP algorithm alternates between finding closest-point correspondences and computing the optimal transformation:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/bbox.h>

#include <vector>
#include <span>
#include <array>
#include <cmath>
#include <optional>
#include <expected>
#include <print>
#include <ranges>
#include <numeric>

namespace geom::reconstruction {

template <floating_point T>
struct rigid_transform {
    std::array<std::array<T, 3>, 3> rotation; // 3x3 matrix
    std::array<T, 3> translation;

    static constexpr auto identity() noexcept -> rigid_transform {
        return {{
            {{1,0,0}},
            {{0,1,0}},
            {{0,0,1}}
        }, {0,0,0}};
    }
};

template <point_3d_like Point3>
[[nodiscard]] auto icp_registration(
    std::span<const Point3> source,
    std::span<const Point3> target,
    std::size_t max_iterations = 100,
    double convergence_threshold = 1e-6)
    -> std::expected<rigid_transform<typename Point3::value_type>, std::errc>
{
    using T = typename Point3::value_type;

    if (source.empty() || target.empty())
        return std::unexpected(std::errc::invalid_argument);

    auto transform = rigid_transform<T>::identity();

    for (std::size_t iter = 0; iter < max_iterations; ++iter) {
        // 1. Find closest-point correspondences
        // For each source point, find nearest in target (use k-d tree)
        std::vector<std::pair<Point3, Point3>> correspondences;

        // 2. Compute optimal rigid transform via SVD
        //    Compute centroids, cross-covariance, then R = UV^T
        Point3 centroid_src{}, centroid_tgt{};
        for (const auto& [s, t] : correspondences) {
            centroid_src = {centroid_src.x() + s.x(),
                            centroid_src.y() + s.y(),
                            centroid_src.z() + s.z()};
            centroid_tgt = {centroid_tgt.x() + t.x(),
                            centroid_tgt.y() + t.y(),
                            centroid_tgt.z() + t.z()};
        }
        auto n = T(correspondences.size());
        centroid_src = {centroid_src.x() / n, centroid_src.y() / n, centroid_src.z() / n};
        centroid_tgt = {centroid_tgt.x() / n, centroid_tgt.y() / n, centroid_tgt.z() / n};

        // Cross-covariance matrix H = sum (s - c_s)(t - c_t)^T
        std::array<std::array<T, 3>, 3> H{};
        for (const auto& [s, t] : correspondences) {
            auto sx = s.x() - centroid_src.x();
            auto sy = s.y() - centroid_src.y();
            auto sz = s.z() - centroid_src.z();
            auto tx = t.x() - centroid_tgt.x();
            auto ty = t.y() - centroid_tgt.y();
            auto tz = t.z() - centroid_tgt.z();
            H[0][0] += sx * tx; H[0][1] += sx * ty; H[0][2] += sx * tz;
            H[1][0] += sy * tx; H[1][1] += sy * ty; H[1][2] += sy * tz;
            H[2][0] += sz * tx; H[2][1] += sz * ty; H[2][2] += sz * tz;
        }

        // SVD: H = U Σ V^T → R = V U^T
        // (Full SVD implementation omitted; use Eigen or custom Jacobi)
        // rigid_transform.compute_svd(H);

        // 3. Apply transform and compute error
        T mean_error = 0;
        std::println("ICP iteration {}: error = {}", iter + 1, mean_error);

        if (mean_error < convergence_threshold) {
            std::println("ICP converged after {} iterations", iter + 1);
            break;
        }
    }

    return transform;
}

} // namespace geom::reconstruction
```

## 34.4 Procrustes Analysis

**Ordinary Procrustes Analysis** finds the optimal similarity transform (rotation, translation, scaling) between two point sets:

```cpp
namespace geom::reconstruction {

template <point_like Point>
struct similarity_transform {
    double scale;
    rigid_transform<typename Point::value_type> rigid;
};

template <point_like Point>
[[nodiscard]] auto procrustes_analysis(
    std::span<const Point> source,
    std::span<const Point> target)
    -> similarity_transform<Point>
{
    // 1. Translate to centroid
    // 2. Scale to unit RMS distance from centroid
    // 3. Compute rotation via SVD
    // 4. Compute optimal scale = trace(H^T R) / trace(source^T source)

    return {1.0, rigid_transform<typename Point::value_type>::identity()};
}

} // namespace geom::reconstruction
```

## 34.5 Reconstruction from Range Data

Range scanners produce a 2.5D depth map. Reconstruction pipelines typically involve:

1. **Filtering**: Remove outliers, smooth noise
2. **Registration**: Align multiple scans (pairwise ICP)
3. **Integration**: Merge into a single surface (volumetric fusion)
4. **Meshing**: Extract surface mesh (marching cubes)

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
struct range_scan {
    std::vector<Point3> points;
    std::array<Point3, 3> sensor_pose; // position + orientation
};

template <point_3d_like Point3>
[[nodiscard]] auto register_scans(
    std::span<const range_scan<Point3>> scans)
    -> std::vector<rigid_transform<typename Point3::value_type>>
{
    std::vector<rigid_transform<typename Point3::value_type>> transforms;

    // Pairwise registration: register each successive scan to the
    // accumulated model using ICP
    for (std::size_t i = 1; i < scans.size(); ++i) {
        auto tf = icp_registration(
            std::span{scans[i].points},
            std::span{scans[0].points}); // simplified; use accumulated
        if (tf)
            transforms.push_back(*tf);
    }

    std::println("Registered {} range scans", scans.size());
    return transforms;
}

// Volumetric fusion using truncated signed distance function (TSDF)
template <point_3d_like Point3>
struct tsdf_volume {
    int resolution_x, resolution_y, resolution_z;
    bbox<typename Point3::value_type> bounds;

    void integrate(const std::vector<Point3>& points,
                   const rigid_transform<typename Point3::value_type>& pose) {
        // For each voxel, project into sensor view
        // Update running weighted average of truncated SDF
    }

    [[nodiscard]] auto extract_surface() -> std::vector<Point3> {
        // Marching cubes on the TSDF grid
        return {};
    }
};

} // namespace geom::reconstruction
```

## 34.6 Robust Estimation with RANSAC

Random Sample Consensus (RANSAC) robustly estimates model parameters in the presence of outliers:

```cpp
namespace geom::reconstruction {

template <point_3d_like Point3>
[[nodiscard]] auto ransac_plane_fit(
    std::span<const Point3> points,
    std::size_t max_iterations = 1000,
    double distance_threshold = 0.01) -> std::optional<std::array<double, 4>>
{
    // Plane: ax + by + cz + d = 0
    std::optional<std::array<double, 4>> best_model;
    std::size_t best_inliers = 0;

    for (std::size_t iter = 0; iter < max_iterations; ++iter) {
        // 1. Randomly sample 3 points
        // 2. Fit plane through them
        // 3. Count inliers within distance_threshold
        // 4. Update best model if more inliers found
    }

    return best_model;
}

} // namespace geom::reconstruction
```

## 34.7 Complexity Summary

| Algorithm | Per Iteration | Total | Notes |
|-----------|--------------|-------|-------|
| ICP | *O*(*n* log *m*) | *O*(*k n* log *m*) | k-d tree queries |
| Procrustes | *O*(*n*) | *O*(*n*) | Closed-form |
| TSDF integration | *O*(*n*) | *O*(*n*) | Per voxel O(1) |
| RANSAC (plane) | *O*(*n*) | *O*(*k n*) | k iterations |

## References

1. Besl, P. J., & McKay, N. D. (1992). "A method for registration of 3-D shapes." *IEEE TPAMI*, 14(2), 239-256.
2. Arun, K. S., Huang, T. S., & Blostein, S. D. (1987). "Least-squares fitting of two 3-D point sets." *IEEE TPAMI*, 9(5), 698-700.
3. Schönemann, P. H. (1966). "A generalized solution of the orthogonal Procrustes problem." *Psychometrika*, 31(1), 1-10.
4. Curless, B., & Levoy, M. (1996). "A volumetric method for building complex models from range images." *Proc. ACM SIGGRAPH*, 303-312.
5. Fischler, M. A., & Bolles, R. C. (1981). "Random sample consensus: A paradigm for model fitting." *Communications of the ACM*, 24(6), 381-395.
6. Rusinkiewicz, S., & Levoy, M. (2001). "Efficient variants of the ICP algorithm." *Proc. 3DIM*, 145-152.
