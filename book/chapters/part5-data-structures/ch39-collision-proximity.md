# Chapter 39: Collision and Proximity

## 39.1 Overview

Proximity problems ask for pairs of objects that are close under some metric. Collision detection asks whether two or more objects intersect. These problems are central to robotics, physical simulation, computer graphics, and motion planning.

## 39.2 Mathematical Background

Let $S = \{p_1, \dots, p_n\} \subset \mathbb{R}^d$ be a set of points. Key proximity structures include:

- **Voronoi diagram**: Partition of space into cells $\text{Vor}(p_i) = \{x \mid \|x - p_i\| \le \|x - p_j\|, \forall j\}$.
- **Delaunay triangulation**: Dual of the Voronoi diagram; the circumcircle of any triangle contains no other points.
- **Well-separated pair decomposition (WSPD)**: A set of pairs of subsets such that every pair of points from different subsets is "close."
- **Bounding volume hierarchies (BVH)**: Axis-aligned bounding boxes (AABB), oriented bounding boxes (OBB), or sphere trees.

For collision detection, the separating axis theorem (SAT) states that two convex objects are disjoint iff there exists a line onto which their projections are disjoint.

## 39.3 Bounding Volume Hierarchy for Collision Detection

```cpp
#include <geom/aabb.h>
#include <geom/point3.h>
#include <geom/sphere3.h>
#include <vector>
#include <span>
#include <memory>
#include <optional>
#include <ranges>
#include <algorithm>

namespace geom {

template <std::floating_point T, size_t Dim = 3>
class BVHNode {
public:
    using AABB = Box<T, Dim>;

    AABB box;

    bool is_leaf() const noexcept { return !left_ && !right_; }

    static auto build_balanced(std::span<const AABB> primitives) -> std::unique_ptr<BVHNode> {
        if (primitives.empty()) return nullptr;
        auto node = std::make_unique<BVHNode>();
        if (primitives.size() == 1) {
            node->box = primitives[0];
            node->prim_id_ = 0;
            return node;
        }
        // Compute centroid bounds and split along longest axis
        auto const& boxes = primitives;
        auto centroid_center = [](AABB const& b) -> Point<T, Dim> {
            return (b.min + b.max) * static_cast<T>(0.5);
        };
        auto axis = longest_axis_of_centroids(boxes);
        std::vector<std::pair<T, size_t>> sorted;
        for (auto const& [i, b] : boxes | std::views::enumerate) {
            sorted.emplace_back(centroid_center(b)[axis], i);
        }
        std::ranges::sort(sorted);
        auto mid = sorted.size() / 2;
        auto left_range = std::span(boxes.data(), mid);
        auto right_range = std::span(boxes.data() + mid, boxes.size() - mid);
        node->left_ = build_balanced(left_range);
        node->right_ = build_balanced(right_range);
        node->box = merge(node->left_->box, node->right_->box);
        return node;
    }

    template <typename IntersectFunc>
    bool collide(BVHNode const* other, IntersectFunc&& leaf_test) const {
        if (!box.intersects(other->box)) return false;
        if (is_leaf() && other->is_leaf()) {
            return leaf_test(prim_id_, other->prim_id_);
        }
        if (other->is_leaf() || (!is_leaf() && box.volume() >= other->box.volume())) {
            return (left_  && left_->collide(other, leaf_test)) ||
                   (right_ && right_->collide(other, leaf_test));
        }
        return (other->left_  && collide(other->left_.get(), leaf_test)) ||
               (other->right_ && collide(other->right_.get(), leaf_test));
    }

private:
    static auto longest_axis_of_centroids(std::span<const AABB> boxes) -> size_t {
        T ext[Dim]{};
        for (auto const& b : boxes) {
            auto c = (b.min + b.max) * static_cast<T>(0.5);
            for (auto d = 0uz; d < Dim; ++d) ext[d] += c[d];
        }
        T max_ext = ext[0];
        size_t axis = 0;
        for (auto d = 1uz; d < Dim; ++d) {
            if (ext[d] > max_ext) { max_ext = ext[d]; axis = d; }
        }
        return axis;
    }

    std::unique_ptr<BVHNode> left_, right_;
    size_t prim_id_{};
};

template <std::floating_point T>
bool sphere_sphere_collide(Sphere3<T> const& a, Sphere3<T> const& b) {
    auto d = distance(a.center, b.center);
    return d <= a.radius + b.radius;
}

template <std::floating_point T>
bool sphere_aabb_collide(Sphere3<T> const& sphere, Box<T, 3> const& box) {
    auto closest = box.clamp(sphere.center);
    return distance_sq(sphere.center, closest) <= sphere.radius * sphere.radius;
}

} // namespace geom
```

## 39.4 Well-Separated Pair Decomposition

```cpp
namespace geom {

template <std::floating_point T, size_t Dim = 3>
class WSPD {
public:
    using Point = geom::Point<T, Dim>;

    struct Pair {
        std::vector<size_t> left, right;
    };

    WSPD(std::span<const Point> points, T s = 1)
        : s_{s > 0 ? s : T{1}}
    {
        build(points);
    }

    auto const& pairs() const noexcept { return pairs_; }

private:
    void build(std::span<const Point> points) {
        // Construct a balanced box-decomposition tree (BBD tree)
        auto root = build_bbd_tree(points);
        // Recursively decompose into well-separated pairs
        decompose(root.get(), root.get());
    }

    struct BBDNode {
        Box<T, Dim> box;
        std::vector<size_t> indices;
        std::unique_ptr<BBDNode> left, right;
    };

    auto build_bbd_tree(std::span<const Point> points) -> std::unique_ptr<BBDNode> {
        // ...
        return {};
    }

    bool well_separated(BBDNode const* a, BBDNode const* b) const {
        auto d = distance(a->box, b->box);
        auto r = std::max(a->box.diagonal() * T{0.5}, b->box.diagonal() * T{0.5});
        return d >= s_ * r;
    }

    void decompose(BBDNode const* a, BBDNode const* b) {
        if (a == b && a->left == nullptr) return;
        if (well_separated(a, b)) {
            pairs_.push_back({a->indices, b->indices});
            return;
        }
        // Recursively split the larger cluster
        auto larger = (a->box.diagonal() >= b->box.diagonal()) ? a : b;
        if (larger == a) {
            if (a->left) decompose(a->left.get(), b);
            if (a->right) decompose(a->right.get(), b);
        } else {
            if (b->left) decompose(a, b->left.get());
            if (b->right) decompose(a, b->right.get());
        }
    }

    T s_;
    std::vector<Pair> pairs_;
};

} // namespace geom
```

## 39.5 GJK Algorithm for Convex Collision

The Gilbert–Johnson–Keerthi (GJK) algorithm uses the Minkowski sum/difference to determine whether two convex shapes intersect, computing the closest points in $O(m + n)$ time.

## 39.6 References

1. Gilbert, E.G., Johnson, D.W., Keerthi, S.S.: A fast procedure for computing the distance between objects in three-dimensional space. IEEE J. Robotics Autom. 4(2), 193–203 (1988).
2. Quinlan, S.: Efficient distance computation between non-convex objects. In: Proc. IEEE ICRA, pp. 3324–3329 (1994).
3. Ericson, C.: Real-Time Collision Detection. Morgan Kaufmann (2005).
4. Callahan, P.B., Kosaraju, S.R.: A decomposition of multidimensional point sets with applications to k-nearest-neighbors and n-body potential fields. J. ACM 42(1), 67–90 (1995).
5. Gottschalk, S., Lin, M.C., Manocha, D.: OBBTree: A hierarchical structure for rapid interference detection. In: Proc. SIGGRAPH, pp. 171–180 (1996).
