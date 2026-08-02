# Chapter 38: Point Location

## 38.1 Overview

Point location is the problem of determining which region of a planar subdivision contains a given query point. Given a decomposition of the plane into polygonal regions (a planar straight-line graph), the goal is to preprocess it so that for any query point, the containing face can be reported efficiently.

## 38.2 Mathematical Background

Let $S$ be a planar subdivision with $n$ vertices, edges, and faces. The classic approaches are:

- **Kirkpatrick's hierarchy**: A $O(\log n)$ query-time, $O(n)$ space method using a hierarchy of increasingly coarse triangulations.
- **Trapezoidal maps**: Used by Mulmuley's randomized incremental algorithm; builds a directed acyclic graph (DAG) of trapezoids.
- **Segment trees and persistent search trees**: Sarnak and Tarjan's persistent red-black trees achieve $O(\log n)$ query.

For a convex subdivision, one can use Dobkin and Lipton's algorithm based on binary search on the slopes of the edges.

The query time lower bound in the comparison model is $\Omega(\log n)$.

## 38.3 Trapezoidal Map Point Location

The following implements a randomized trapezoidal-map point location structure. The subdivision is built incrementally by inserting segments in random order.

```cpp
#include <geom/point2.h>
#include <geom/segment2.h>
#include <geom/box2.h>
#include <vector>
#include <optional>
#include <memory>
#include <ranges>
#include <random>
#include <algorithm>
#include <concepts>

namespace geom {

template <std::floating_point T>
struct Trapezoid {
    T left_x, right_x;
    std::optional<T> top_y, bot_y;
    int face_id;
    std::unique_ptr<Trapezoid> top_left, top_right;
    std::unique_ptr<Trapezoid> bot_left, bot_right;
    bool leaf{true};
};

template <std::floating_point T>
class PointLocator {
public:
    explicit PointLocator(std::vector<Segment2<T>> segments)
        : segments_{std::move(segments)}
    {
        build();
    }

    auto locate(Point2<T> const& q) const -> int {
        auto const* node = root_.get();
        while (node && !node->leaf) {
            if (node->left_x <= q.x && q.x <= node->right_x) {
                if (q.y >= node->top_y.value_or(q.y)) {
                    node = node->top_right.get();
                } else if (q.y <= node->bot_y.value_or(q.y)) {
                    node = node->bot_left.get();
                } else {
                    node = node->top_left.get();
                }
            } else if (q.x < node->left_x) {
                // Search in left child
                if (q.y > node->top_y.value_or(q.y)) {
                    node = node->top_left.get();
                } else {
                    node = node->bot_left.get();
                }
            } else {
                if (q.y > node->top_y.value_or(q.y)) {
                    node = node->top_right.get();
                } else {
                    node = node->bot_right.get();
                }
            }
        }
        return node ? node->face_id : -1;
    }

private:
    void build() {
        std::mt19937 rng{std::random_device{}()};
        std::ranges::shuffle(segments_, rng);
        root_ = std::make_unique<Trapezoid<T>>();
        root_->left_x = -std::numeric_limits<T>::infinity();
        root_->right_x = std::numeric_limits<T>::infinity();
        // Recursively refine the trapezoidal map
        for (auto const& seg : segments_) {
            refine(root_, seg);
        }
    }

    void refine(std::unique_ptr<Trapezoid<T>>& node, Segment2<T> const& seg) {
        if (!node->leaf) {
            refine(node->top_left, seg);
            refine(node->top_right, seg);
            refine(node->bot_left, seg);
            refine(node->bot_right, seg);
            return;
        }
        split_by_segment(node, seg);
    }

    void split_by_segment(std::unique_ptr<Trapezoid<T>>& node, Segment2<T> const& seg);
    
    std::vector<Segment2<T>> segments_;
    std::unique_ptr<Trapezoid<T>> root_;
};

} // namespace geom
```

## 38.4 Kirkpatrick's Hierarchy

A simpler hierarchy-based approach uses repeatedly removing independent sets of low-degree vertices:

```cpp
namespace geom {

template <std::floating_point T>
class KirkpatrickPointLocator {
public:
    explicit KirkpatrickPointLocator(std::vector<Triangle2<T>> triangulation)
        : finest_{std::move(triangulation)}
    {
        build_hierarchy();
    }

    auto locate(Point2<T> const& q) const -> int {
        // Start from coarsest level, refine down
        int face = coarsest_query(q);
        for (auto const& level : hierarchy_ | std::views::reverse) {
            face = refine_in_level(level, q, face);
        }
        return face;
    }

private:
    void build_hierarchy() {
        // Repeatedly remove independent sets of degree <= 8
        // Retriangulate holes, build parent->child pointers
    }

    int coarsest_query(Point2<T> const& q) const;
    int refine_in_level(auto const& level, Point2<T> const& q, int prev_face) const;

    std::vector<Triangle2<T>> finest_;
    std::vector<std::vector<Triangle2<T>>> hierarchy_;
};

} // namespace geom
```

## 38.5 Persistent Search Tree Method

Using persistent red-black trees (Sarnak & Tarjan), one can answer vertical ray shooting and point location in $O(\log n)$ time with $O(n \log n)$ preprocessing and $O(n)$ space.

## 38.6 References

1. Kirkpatrick, D.G.: Optimal search in planar subdivisions. SIAM J. Comput. 12(1), 28–35 (1983).
2. Sarnak, N., Tarjan, R.E.: Planar point location using persistent search trees. Commun. ACM 29(7), 669–679 (1986).
3. Mulmuley, K.: A fast planar partition algorithm. In: Proc. 29th FOCS, pp. 580–589 (1988).
4. de Berg, M., Cheong, O., van Kreveld, M., Overmars, M.: Computational Geometry: Algorithms and Applications, 3rd edn. Springer (2008).
5. Edelsbrunner, H., Guibas, L.J., Stolfi, J.: Optimal point location in a monotone subdivision. SIAM J. Comput. 15(2), 317–340 (1986).
6. Preparata, F.P., Shamos, M.I.: Computational Geometry: An Introduction. Springer (1985).
