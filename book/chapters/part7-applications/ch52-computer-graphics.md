# Chapter 52: Computer Graphics

## 52.1 Introduction

Computer graphics relies on computational geometry for rendering, modeling, animation, and simulation. Core geometric problems include ray–triangle intersection, collision detection, mesh simplification, and visibility computation.

## 52.2 Ray Tracing

Ray tracing determines the first surface intersected by a ray. The kernel operation is ray–triangle intersection using the Möller–Trumbore algorithm.

### 52.2.1 Acceleration Structures

**Bounding Volume Hierarchies** (BVHs) organize primitives into a tree of axis-aligned bounding boxes (AABBs). Each node stores an AABB; traversal prunes subtrees whose AABB the ray misses.

## 52.3 Collision Detection

Discrete collision detection checks for overlap between pairs of objects at discrete time steps. The **separating axis theorem** (SAT) states that two convex bodies are disjoint iff there exists a line (axis) onto which their projections do not overlap.

## 52.4 Mesh Processing

Mesh simplification reduces vertex count while preserving shape using quadric error metrics (QEM). Remeshing, subdivision, and parameterization are also fundamental.

## 52.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/ray>
#include <geom/triangle>
#include <geom/bbox>
#include <geom/matrix>
#include <vector>
#include <array>
#include <optional>
#include <print>
#include <ranges>
#include <algorithm>
#include <memory>

namespace geom {

// Möller–Trumbore ray–triangle intersection
template <std::floating_point T>
struct hit_record {
    T     t;       // ray parameter at hit
    T     u, v;    // barycentric coordinates
    point<T, 3> normal;
};

template <std::floating_point T>
auto intersect_ray_triangle(
    const ray<T, 3>& r,
    const triangle<T, 3>& tri
) -> std::optional<hit_record<T>> {

    const auto& [v0, v1, v2] = tri;
    vec<T, 3> e1 = v1 - v0;
    vec<T, 3> e2 = v2 - v0;
    vec<T, 3> pvec = cross(r.direction(), e2);
    T det = dot(e1, pvec);

    if (std::abs(det) < std::numeric_limits<T>::epsilon())
        return std::nullopt;

    T inv_det = T{1} / det;
    vec<T, 3> tvec = r.origin() - v0;
    T u = dot(tvec, pvec) * inv_det;
    if (u < T{0} || u > T{1}) return std::nullopt;

    vec<T, 3> qvec = cross(tvec, e1);
    T v = dot(r.direction(), qvec) * inv_det;
    if (v < T{0} || u + v > T{1}) return std::nullopt;

    T t = dot(e2, qvec) * inv_det;
    if (t < T{0}) return std::nullopt;

    return hit_record<T>{.t = t, .u = u, .v = v, .normal = normalized(cross(e1, e2))};
}

// AABB for BVH
template <std::floating_point T>
struct aabb {
    point<T, 3> min, max;

    bool intersect(const ray<T, 3>& r) const {
        T tmin = -std::numeric_limits<T>::max();
        T tmax =  std::numeric_limits<T>::max();
        for (int i = 0; i < 3; ++i) {
            T inv_d = T{1} / r.direction()[i];
            T t0 = (min[i] - r.origin()[i]) * inv_d;
            T t1 = (max[i] - r.origin()[i]) * inv_d;
            if (inv_d < T{0}) std::swap(t0, t1);
            tmin = std::max(tmin, t0);
            tmax = std::min(tmax, t1);
            if (tmax <= tmin) return false;
        }
        return true;
    }
};

// BVH node
template <std::floating_point T>
struct bvh_node {
    aabb<T> bounds;
    int left, right;      // child indices (-1 for leaf)
    int tri_start, tri_count; // triangle range for leaf
};

template <std::floating_point T>
class bvh {
    std::vector<bvh_node<T>> nodes_;
    std::vector<triangle<T, 3>> triangles_;

    int build(std::span<int> tri_indices, int depth = 0) {
        int idx = static_cast<int>(nodes_.size());
        nodes_.push_back({});

        // Compute bounds
        aabb<T> bounds{{
            std::numeric_limits<T>::max(),
            std::numeric_limits<T>::max(),
            std::numeric_limits<T>::max()
        }, {
            -std::numeric_limits<T>::max(),
            -std::numeric_limits<T>::max(),
            -std::numeric_limits<T>::max()
        }};

        for (int i : tri_indices) {
            const auto& tri = triangles_[i];
            for (int j = 0; j < 3; ++j) {
                for (int d = 0; d < 3; ++d) {
                    bounds.min[d] = std::min(bounds.min[d], tri[j][d]);
                    bounds.max[d] = std::max(bounds.max[d], tri[j][d]);
                }
            }
        }
        nodes_[idx].bounds = bounds;

        if (tri_indices.size() <= 4) {
            nodes_[idx].left = nodes_[idx].right = -1;
            nodes_[idx].tri_start = static_cast<int>(tri_indices.data() - &triangles_[0]);
            nodes_[idx].tri_count = static_cast<int>(tri_indices.size());
            return idx;
        }

        // Split along longest axis (median split — simplified)
        int axis = 0;
        vec<T, 3> extent = bounds.max - bounds.min;
        if (extent[1] > extent[0]) axis = 1;
        if (extent[2] > extent[axis]) axis = 2;

        auto mid = tri_indices.begin() + tri_indices.size() / 2;
        std::nth_element(tri_indices.begin(), mid, tri_indices.end(),
            [&](int a, int b) {
                return triangles_[a].centroid()[axis] < triangles_[b].centroid()[axis];
            });

        std::span<int> left_span(tri_indices.begin(), mid);
        std::span<int> right_span(mid, tri_indices.end());

        nodes_[idx].left = build(left_span, depth + 1);
        nodes_[idx].right = build(right_span, depth + 1);
        return idx;
    }

public:
    bvh(std::vector<triangle<T, 3>> tris) : triangles_(std::move(tris)) {
        std::vector<int> indices(triangles_.size());
        std::ranges::iota(indices, 0);
        build(indices);
    }

    // Fast ray–mesh intersection
    std::optional<std::pair<int, hit_record<T>>> intersect(const ray<T, 3>& r) const {
        std::optional<std::pair<int, hit_record<T>>> closest;
        constexpr int stack_size = 64;
        int stack[stack_size];
        int sp = 0;
        stack[sp++] = 0;

        while (sp > 0) {
            int idx = stack[--sp];
            const auto& node = nodes_[idx];

            if (!node.bounds.intersect(r)) continue;

            if (node.left < 0) {
                // Leaf — test triangles
                for (int i = 0; i < node.tri_count; ++i) {
                    auto hit = intersect_ray_triangle(r, triangles_[node.tri_start + i]);
                    if (hit && (!closest || hit->t < closest->second.t)) {
                        closest = std::make_pair(node.tri_start + i, *hit);
                    }
                }
            } else {
                stack[sp++] = node.right;
                stack[sp++] = node.left;
            }
        }

        return closest;
    }
};

// Separating axis theorem for 2D convex polygons
template <std::floating_point T>
bool sat_overlap(
    const polygon<T>& a,
    const polygon<T>& b
) {
    auto axes = [](const polygon<T>& p) -> std::vector<vec<T, 2>> {
        std::vector<vec<T, 2>> result;
        auto verts = p.vertices();
        for (size_t i = 0; i < verts.size(); ++i) {
            const auto& v0 = verts[i];
            const auto& v1 = verts[(i + 1) % verts.size()];
            vec<T, 2> edge = v1 - v0;
            result.push_back(vec<T, 2>{-edge.y(), edge.x()}); // normal
        }
        return result;
    };

    auto project = [](const polygon<T>& p, const vec<T, 2>& axis) -> std::pair<T, T> {
        T min = std::numeric_limits<T>::max();
        T max = -std::numeric_limits<T>::max();
        for (const auto& v : p.vertices()) {
            T proj = dot(v, axis);
            min = std::min(min, proj);
            max = std::max(max, proj);
        }
        return {min, max};
    };

    for (const auto& axis : axes(a)) {
        auto [min_a, max_a] = project(a, axis);
        auto [min_b, max_b] = project(b, axis);
        if (max_a < min_b || max_b < min_a) return false;
    }
    for (const auto& axis : axes(b)) {
        auto [min_a, max_a] = project(a, axis);
        auto [min_b, max_b] = project(b, axis);
        if (max_a < min_b || max_b < min_a) return false;
    }
    return true;
}

} // namespace geom
```

## 52.6 Applications

- **Real-time rendering**: ray tracing on GPU via BVH traversal
- **Physics simulation**: discrete and continuous collision detection
- **3D modeling**: boolean operations on triangle meshes

## References

1. Pharr, M., Jakob, W., Humphreys, G. *Physically Based Rendering: From Theory to Implementation*. 3rd ed., Morgan Kaufmann, 2016.
2. Ericson, C. *Real-Time Collision Detection*. Morgan Kaufmann, 2005.
3. Möller, T., Trumbore, B. Fast, minimum storage ray–triangle intersection. *J. Graphics Tools* 2(1):21–28, 1997.
4. Garland, M., Heckbert, P. S. Surface simplification using quadric error metrics. *Proc. SIGGRAPH*, 209–216, 1997.
