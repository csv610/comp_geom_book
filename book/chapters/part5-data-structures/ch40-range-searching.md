# Chapter 40: Range Searching

## 40.1 Overview

Range searching asks: given a set of points $P \subset \mathbb{R}^d$ and a query region $Q$ (typically an axis-aligned rectangle, simplex, or ball), report or count the points in $P \cap Q$. It is a fundamental problem in spatial databases, GIS, and computational statistics.

## 40.2 Mathematical Background

Let $n = |P|$. The main data structures are:

- **$k$d-tree**: A binary tree splitting alternately on each dimension. $O(\log n)$ query expected for balanced random data, $O(n^{1-1/d} + k)$ worst-case.
- **Range tree**: $O(\log^{d-1} n + k)$ query time with $O(n \log^{d-1} n)$ space.
- **Priority search tree**: Supports 3-sided rectangular queries in $O(\log n + k)$.
- **R-tree**: B-tree generalization for spatial objects; good practical performance.
- **Quad/Oct-tree**: Recursive space subdivision into $2^d$ children per node.

The fractional cascading technique can shave off a $\log n$ factor from range trees.

## 40.3 Orthogonal Range Counting with a $k$d-Tree

```cpp
#include <geom/point2.h>
#include <geom/box2.h>
#include <vector>
#include <memory>
#include <algorithm>
#include <ranges>
#include <random>
#include <span>

namespace geom {

template <std::floating_point T, size_t Dim = 2>
class KDTree {
public:
    using Point = geom::Point<T, Dim>;

    explicit KDTree(std::span<const Point> points) {
        points_.assign(points.begin(), points.end());
        root_ = build(0, points_.size(), 0);
    }

    auto count_in_box(Box<T, Dim> const& box) const -> size_t {
        return count_in_box(root_.get(), box, 0);
    }

    auto range_search(Box<T, Dim> const& box) const -> std::vector<Point> {
        std::vector<Point> result;
        range_search(root_.get(), box, 0, result);
        return result;
    }

private:
    struct Node {
        Point point;
        std::unique_ptr<Node> left, right;
    };

    auto build(size_t l, size_t r, size_t depth) -> std::unique_ptr<Node> {
        if (l >= r) return nullptr;
        auto axis = depth % Dim;
        auto mid = l + (r - l) / 2;
        std::nth_element(points_.begin() + l, points_.begin() + mid,
                         points_.begin() + r,
                         [axis](Point const& a, Point const& b) {
                             return a[axis] < b[axis];
                         });
        auto node = std::make_unique<Node>(points_[mid]);
        node->left  = build(l, mid, depth + 1);
        node->right = build(mid + 1, r, depth + 1);
        return node;
    }

    auto count_in_box(Node const* node, Box<T, Dim> const& box, size_t depth) const -> size_t {
        if (!node) return 0;
        size_t count = box.contains(node->point) ? 1 : 0;
        auto axis = depth % Dim;
        if (node->point[axis] >= box.min[axis]) {
            count += count_in_box(node->left.get(), box, depth + 1);
        }
        if (node->point[axis] <= box.max[axis]) {
            count += count_in_box(node->right.get(), box, depth + 1);
        }
        return count;
    }

    void range_search(Node const* node, Box<T, Dim> const& box, size_t depth,
                      std::vector<Point>& out) const {
        if (!node) return;
        if (box.contains(node->point)) out.push_back(node->point);
        auto axis = depth % Dim;
        if (node->point[axis] >= box.min[axis]) {
            range_search(node->left.get(), box, depth + 1, out);
        }
        if (node->point[axis] <= box.max[axis]) {
            range_search(node->right.get(), box, depth + 1, out);
        }
    }

    std::vector<Point> points_;
    std::unique_ptr<Node> root_;
};

} // namespace geom
```

## 40.4 Range Tree with Fractional Cascading

```cpp
namespace geom {

template <std::floating_point T>
class RangeTree2D {
public:
    using Point = geom::Point2<T>;

    explicit RangeTree2D(std::span<const Point> points) {
        pts_.assign(points.begin(), points.end());
        std::ranges::sort(pts_, {}, &Point::x);
        root_ = build(0, pts_.size());
    }

    auto count(Box2<T> const& q) const -> size_t {
        // Count points in [q.xmin, q.xmax] × [q.ymin, q.ymax]
        auto [l, r] = find_split(q.xmin(), q.xmax());
        if (!l || !r) return 0;
        size_t count = query_left(l, q) + query_right(r, q);
        if (l == r) {
            // Single node case
        }
        return count;
    }

private:
    struct Node {
        T x;
        std::vector<T> y_sorted; // sorted y-values in subtree
        std::vector<int> left_link, right_link; // for fractional cascading
        std::unique_ptr<Node> left, right;
    };

    auto build(size_t l, size_t r) -> std::unique_ptr<Node> {
        if (l >= r) return nullptr;
        auto mid = l + (r - l) / 2;
        auto node = std::make_unique<Node>();
        node->x = pts_[mid].x;
        node->left  = build(l, mid);
        node->right = build(mid + 1, r);

        // Merge y-lists from children
        node->y_sorted.clear();
        auto collect_y = [this](Node const* child) {
            if (!child) return std::span<const T>{};
            return std::span(child->y_sorted);
        };
        auto left_ys  = collect_y(node->left.get());
        auto right_ys = collect_y(node->right.get());
        std::ranges::merge(left_ys, right_ys,
                           std::back_inserter(node->y_sorted));

        // Build fractional cascading links
        node->left_link.resize(node->y_sorted.size());
        node->right_link.resize(node->y_sorted.size());
        // ... (implementation omitted for brevity)
        return node;
    }

    auto find_split(T xmin, T xmax) const -> std::pair<Node const*, Node const*>;
    size_t query_left(Node const*, Box2<T> const&) const;
    size_t query_right(Node const*, Box2<T> const&) const;

    std::vector<Point> pts_;
    std::unique_ptr<Node> root_;
};

} // namespace geom
```

## 40.5 Simplex Range Searching

For halfspace and simplex queries, tradeoffs exist between query time and space:

- **Partition trees** (Matoušek, Chazelle): $O(n^{1-1/d} + k)$ query time with $O(n)$ space.
- **Cutting trees**: Based on $\varepsilon$-cuttings; optimal for $d = 2$, $O(\log n + k)$ query.

## 40.6 References

1. Bentley, J.L.: Multidimensional binary search trees used for associative searching. Commun. ACM 18(9), 509–517 (1975).
2. de Berg, M., Cheong, O., van Kreveld, M., Overmars, M.: Computational Geometry: Algorithms and Applications, 3rd edn. Springer (2008).
3. Matoušek, J.: Range searching with efficient hierarchical cuttings. Discrete Comput. Geom. 10(2), 157–182 (1993).
4. Chazelle, B.: Lower bounds for orthogonal range searching. J. ACM 37(2), 200–212 (1990).
5. Guttman, A.: R-trees: A dynamic index structure for spatial searching. In: Proc. ACM SIGMOD, pp. 47–57 (1984).
6. Chan, T.M.: Optimal partition trees. Discrete Comput. Geom. 47(4), 661–690 (2012).
