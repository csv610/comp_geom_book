# Chapter 41: Ray Shooting and Visibility

## 41.1 Overview

Ray shooting queries ask: given a ray (origin + direction), find the first object in a scene that the ray intersects. It is the core operation in ray tracing, hidden surface removal, shadow computation, and visual hull determination.

## 41.2 Mathematical Background

Let $\mathcal{O} = \{O_1, \dots, O_n\}$ be a set of objects in $\mathbb{R}^d$. A ray is a half-line $r(t) = p + t \vec{d}$, $t \ge 0$. The ray-shooting query returns $\min\{t > 0 \mid r(t) \in \bigcup_i O_i\}$.

Key data structures:

- **Grid (uniform spatial subdivision)**: Partition space into cells; intersect ray with cells via 3D DDA traversal.
- **$k$d-tree / BVH**: Accelerate by traversing a spatial index; $O(\log n)$ expected.
- **Octree**: Adaptive subdivision; efficient for non-uniform distributions.
- **Grid-based approaches**: Hough transform, Plücker coordinates for lines in 3D.

For polyhedral scenes, the **beam tracing** method constructs exact visibility regions.

## 41.3 Ray–BVH Traversal

```cpp
#include <geom/ray3.h>
#include <geom/point3.h>
#include <geom/aabb.h>
#include <geom/triangle3.h>
#include <vector>
#include <memory>
#include <optional>
#include <limits>

namespace geom {

template <std::floating_point T>
struct HitRecord {
    T t;
    Point3<T> point;
    Vector3<T> normal;
    size_t prim_id;
};

template <std::floating_point T>
class BVHAccel {
public:
    using AABB = Box<T, 3>;
    using Ray = Ray3<T>;

    BVHAccel(std::vector<Triangle3<T>> triangles, size_t leaf_size = 4)
        : tris_{std::move(triangles)}, leaf_size_{leaf_size}
    {
        build();
    }

    auto intersect(Ray const& ray) const -> std::optional<HitRecord<T>> {
        auto hit = std::optional<HitRecord<T>>{};
        traverse(root_.get(), ray, hit);
        return hit;
    }

private:
    struct Node {
        AABB box;
        std::unique_ptr<Node> left, right;
        size_t tri_start, tri_end; // index range into global triangles
    };

    auto build_node(size_t start, size_t end, size_t depth) -> std::unique_ptr<Node> {
        auto node = std::make_unique<Node>();
        node->tri_start = start;
        node->tri_end = end;

        // Compute AABB for this range
        AABB box;
        for (auto i = start; i < end; ++i) {
            for (auto const& v : tris_[i].vertices()) {
                box = merge(box, AABB::from_point(v));
            }
        }
        node->box = box;

        if (end - start <= leaf_size_) return node;

        // SAH-based split
        auto [split_axis, split_pos] = find_sah_split(start, end, box);
        if (split_axis == -1) return node; // no good split found

        auto mid = partition(start, end, split_axis, split_pos);
        if (mid == start || mid == end) return node;

        node->left  = build_node(start, mid, depth + 1);
        node->right = build_node(mid, end, depth + 1);
        return node;
    }

    void build() {
        root_ = build_node(0, tris_.size(), 0);
    }

    void traverse(Node const* node, Ray const& ray,
                  std::optional<HitRecord<T>>& best) const {
        if (!node) return;
        auto t_min = T{0}, t_max = std::numeric_limits<T>::max();
        if (!node->box.intersect(ray, t_min, t_max)) return;
        if (best && t_min >= best->t) return;

        if (!node->left && !node->right) {
            for (auto i = node->tri_start; i < node->tri_end; ++i) {
                auto hit = intersect_ray_triangle(ray, tris_[i]);
                if (hit && (!best || hit->t < best->t)) best = hit;
            }
            return;
        }

        // Traverse closer child first
        auto t_left  = node->left  ? ray_closest_t(node->left->box, ray)  : T{};
        auto t_right = node->right ? ray_closest_t(node->right->box, ray) : T{};
        auto* first  = (t_left <= t_right) ? node->left.get()  : node->right.get();
        auto* second = (t_left <= t_right) ? node->right.get() : node->left.get();
        traverse(first, ray, best);
        traverse(second, ray, best);
    }

    auto find_sah_split(size_t start, size_t end, AABB const& box) const
        -> std::pair<int, T>;

    auto partition(size_t start, size_t end, int axis, T pos) -> size_t;

    auto intersect_ray_triangle(Ray const& ray, Triangle3<T> const& tri) const
        -> std::optional<HitRecord<T>>;

    std::vector<Triangle3<T>> tris_;
    std::unique_ptr<Node> root_;
    size_t leaf_size_;
};

} // namespace geom
```

## 41.4 3D Grid Traversal (Amanatides & Woo)

```cpp
namespace geom {

template <std::floating_point T>
struct Grid3D {
    struct Cell { std::vector<size_t> prims; };
    Vec3<size_t> dims;
    Box<T, 3> bounds;
    std::vector<Cell> cells;

    auto traverse(Ray3<T> const& ray) const -> std::optional<HitRecord<T>> {
        // Amanatides-Woo 3D DDA
        auto inv_dir = ray.dir.inv();
        auto pos = world_to_grid(ray.origin);
        auto step = Vec3<int>{
            ray.dir.x >= 0 ? 1 : -1,
            ray.dir.y >= 0 ? 1 : -1,
            ray.dir.z >= 0 ? 1 : -1,
        };
        auto t_delta = Vec3<T>{
            inv_dir.x * (bounds.size().x / T(dims.x)),
            inv_dir.y * (bounds.size().y / T(dims.y)),
            inv_dir.z * (bounds.size().z / T(dims.z)),
        };
        auto t_max = Vec3<T>{
            ((pos.x + (step.x > 0 ? 1 : 0)) * cell_size().x - ray.origin.x) * inv_dir.x,
            ((pos.y + (step.y > 0 ? 1 : 0)) * cell_size().y - ray.origin.y) * inv_dir.y,
            ((pos.z + (step.z > 0 ? 1 : 0)) * cell_size().z - ray.origin.z) * inv_dir.z,
        };

        // Walk grid
        auto best = std::optional<HitRecord<T>>{};
        while (in_bounds(pos)) {
            auto const& cell = cell_at(pos);
            for (auto pid : cell.prims) {
                auto hit = intersect_ray_triangle(ray, prims_[pid]);
                if (hit && (!best || hit->t < best->t)) best = hit;
            }
            // Step to next cell
            if (t_max.x < t_max.y) {
                if (t_max.x < t_max.z) { pos.x += step.x; t_max.x += t_delta.x; }
                else                   { pos.z += step.z; t_max.z += t_delta.z; }
            } else {
                if (t_max.y < t_max.z) { pos.y += step.y; t_max.y += t_delta.y; }
                else                   { pos.z += step.z; t_max.z += t_delta.z; }
            }
        }
        return best;
    }

    Vec3<size_t> world_to_grid(Point3<T> const&) const;
    Cell const& cell_at(Vec3<size_t> const&) const;
    bool in_bounds(Vec3<int> const&) const;
    Vec3<T> cell_size() const;
    std::vector<geom::Triangle3<T>> prims_;
};

} // namespace geom
```

## 41.5 Visibility from a Point

For computing the visible region from a viewpoint among polygons, the **visibility complex** (Durand et al.) and **aspect graph** provide a theoretical framework. Practical methods use **shadow maps**, **shadow volumes**, or **hardware depth buffering**.

## 41.6 References

1. Amanatides, J., Woo, A.: A fast voxel traversal algorithm for ray tracing. In: Proc. Eurographics, pp. 3–10 (1987).
2. Wald, I., Boulos, S., Shirley, P.: Ray tracing deformable scenes using dynamic bounding volume hierarchies. ACM Trans. Graph. 26(1), 6 (2007).
3. Pharr, M., Jakob, W., Humphreys, G.: Physically Based Rendering, 3rd edn. Morgan Kaufmann (2016).
4. Durand, F., Drettakis, G., Puech, C.: The visibility complex: A unified approach to visibility. In: Proc. ICCV, pp. 606–613 (1995).
5. Arvo, J., Kirk, D.: A survey of ray tracing acceleration techniques. In: An Introduction to Ray Tracing, pp. 201–256. Academic Press (1989).
6. Havran, V.: Heuristic Ray Shooting Algorithms. Ph.D. thesis, Czech Technical University (2000).
