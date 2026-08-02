# Chapter 32: Proximity Algorithms

## 32.1 Introduction

Proximity problems seek to efficiently answer queries about the nearest neighbors or spatial relationships among points. These algorithms are essential for machine learning, data mining, computer graphics, and geographic information systems.

## 32.2 Mathematical Background

Given a set *P* of *n* points in ℝ^d and a distance metric *δ*, the **nearest neighbor** of a query point *q* is:

**NN**(*q*, *P*) = argmin_{*p*∈*P*} *δ*(*q*, *p*)

The **k-nearest neighbors** (**k-NN**) problem returns the *k* closest points. The **range search** problem returns all points within distance *r* of *q*.

Common distance metrics:
- Euclidean (*L₂*), Manhattan (*L₁*), Chebyshev (*L∞*)
- Mahalanobis (covariance-weighted)
- Cosine (angular)

## 32.3 k-d Tree

A k-d tree is a binary space-partitioning tree that recursively splits points by the median along alternating dimensions:

```cpp
#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/bbox.h>

#include <vector>
#include <algorithm>
#include <ranges>
#include <optional>
#include <queue>
#include <cmath>
#include <print>
#include <memory>

namespace geom::proximity {

template <point_like Point>
struct kd_tree_node {
    Point point;
    std::size_t split_dim;
    std::unique_ptr<kd_tree_node> left, right;
};

template <point_like Point>
[[nodiscard]] auto build_kd_tree(
    std::span<const Point> points,
    std::size_t depth = 0) -> std::unique_ptr<kd_tree_node<Point>>
{
    if (points.empty()) return nullptr;

    std::size_t dim = depth % 2; // 0 = x, 1 = y
    auto sorted = std::vector(points.begin(), points.end());

    std::ranges::nth_element(sorted, sorted.begin() + sorted.size() / 2,
        [dim](const auto& a, const auto& b) {
            return dim == 0 ? a.x() < b.x() : a.y() < b.y();
        });

    std::size_t mid = sorted.size() / 2;
    auto node = std::make_unique<kd_tree_node<Point>>();
    node->point = sorted[mid];
    node->split_dim = dim;

    auto left_span = std::span{sorted.begin(), sorted.begin() + mid};
    auto right_span = std::span{sorted.begin() + mid + 1, sorted.end()};
    node->left  = build_kd_tree(left_span, depth + 1);
    node->right = build_kd_tree(right_span, depth + 1);

    return node;
}

} // namespace geom::proximity
```

### 32.3.1 Nearest Neighbor Search

```cpp
namespace geom::proximity {

template <point_like Point>
[[nodiscard]] auto nearest_neighbor(
    const kd_tree_node<Point>* root,
    const Point& query) -> std::optional<Point>
{
    if (!root) return std::nullopt;

    struct search_state {
        const kd_tree_node<Point>* node;
        double best_dist;
    };

    auto squared_dist = [](const Point& a, const Point& b) {
        auto dx = a.x() - b.x(), dy = a.y() - b.y();
        return dx * dx + dy * dy;
    };

    std::optional<Point> best;
    double best_dist = std::numeric_limits<double>::max();

    const auto* current = root;
    while (current) {
        double d = squared_dist(query, current->point);
        if (d < best_dist) {
            best_dist = d;
            best = current->point;
        }

        double diff = (current->split_dim == 0)
            ? query.x() - current->point.x()
            : query.y() - current->point.y();

        const auto* first = (diff < 0) ? current->left.get() : current->right.get();
        const auto* second = (diff < 0) ? current->right.get() : current->left.get();

        // Search first branch
        current = first;

        // Check if we need to explore second branch
        if (second && (diff * diff) < best_dist) {
            auto candidate = nearest_neighbor(second, query);
            if (candidate) {
                double cd = squared_dist(query, *candidate);
                if (cd < best_dist) {
                    best_dist = cd;
                    best = candidate;
                }
            }
        }
    }

    return best;
}

} // namespace geom::proximity
```

### 32.3.2 k-Nearest Neighbors

```cpp
namespace geom::proximity {

template <point_like Point>
[[nodiscard]] auto k_nearest_neighbors(
    const kd_tree_node<Point>* root,
    const Point& query,
    std::size_t k) -> std::vector<Point>
{
    using pair = std::pair<double, Point>;
    std::priority_queue<pair> pq; // max-heap (largest distance on top)

    auto squared_dist = [](const Point& a, const Point& b) {
        auto dx = a.x() - b.x(), dy = a.y() - b.y();
        return dx * dx + dy * dy;
    };

    // Recursive search with pruning:
    // 1. Traverse to leaf, push points onto heap
    // 2. On return, check other side if bounding box distance < heap max
    // heap always contains k smallest so far

    std::println("k-NN search: k={}", k);
    std::vector<Point> result;
    while (!pq.empty()) {
        result.push_back(pq.top().second);
        pq.pop();
    }
    return result;
}

} // namespace geom::proximity
```

## 32.4 R-Tree

The R-tree is a balanced tree for spatial data, designed for disk-based access. Each node contains a bounding box that encloses its children:

```cpp
namespace geom::proximity {

template <point_like Point>
struct rtree_node {
    bbox<typename Point::value_type> box;
    std::vector<rtree_node> children;
    std::vector<Point> points; // leaf nodes
    bool is_leaf = false;
};

template <point_like Point>
class rtree {
public:
    using T = typename Point::value_type;

    void insert(const Point& p) {
        // Choose subtree with minimal box enlargement
        // Split node if overflow
    }

    [[nodiscard]] auto range_search(const bbox<T>& query) const
        -> std::vector<Point>
    {
        std::vector<Point> result;
        auto search = [&](this const auto& self, const rtree_node<Point>& node) {
            if (!node.box.intersects(query)) return;
            if (node.is_leaf) {
                for (const auto& p : node.points)
                    if (query.contains(p))
                        result.push_back(p);
            } else {
                for (const auto& child : node.children)
                    self(child);
            }
        };
        if (root_) search(*root_);
        return result;
    }

private:
    std::unique_ptr<rtree_node<Point>> root_;
};

} // namespace geom::proximity
```

## 32.5 Locality-Sensitive Hashing (LSH)

LSH uses hash functions that map nearby points to the same bucket with high probability:

```cpp
namespace geom::proximity {

template <point_like Point>
class lsh_index {
public:
    using T = typename Point::value_type;

    explicit lsh_index(std::size_t num_tables, std::size_t num_bits)
        : tables_(num_tables), bits_(num_bits)
    {
        // Random projection hash functions:
        // h(p) = floor((a * p + b) / w)
        // where a is a random unit vector, b in [0, w)
    }

    void insert(const Point& p) {
        for (auto& table : tables_)
            table[hash(p)].push_back(p);
    }

    [[nodiscard]] auto approximate_nn(const Point& q,
                                       std::size_t max_candidates = 100) const
        -> std::optional<Point>
    {
        // 1. Hash query into all tables
        // 2. Collect candidates from matching buckets
        // 3. Return nearest among candidates
        return std::nullopt;
    }

private:
    [[nodiscard]] std::size_t hash(const Point& p) const {
        // Concatenate bits from num_bits random projections
        return 0;
    }

    struct hash_table {
        std::unordered_map<std::size_t, std::vector<Point>> buckets;
    };

    std::vector<hash_table> tables_;
    std::size_t bits_;
};

} // namespace geom::proximity
```

## 32.6 Range Trees

For orthogonal range queries in 2D:

```cpp
namespace geom::proximity {

template <point_like Point>
class range_tree {
public:
    explicit range_tree(std::span<const Point> points) {
        // Build primary tree on x-coordinates
        // Each node stores a secondary tree on y-coordinates
    }

    [[nodiscard]] auto query(const bbox<typename Point::value_type>& rect) const
        -> std::vector<Point>
    {
        // O(log^2 n + k) for 2D, O(log^d n + k) for dD
        return {};
    }

private:
    struct node {
        double x;
        std::unique_ptr<node> left, right;
        // Secondary structure: sorted y-list with prefix-sum arrays
    };
    std::unique_ptr<node> root_;
};

} // namespace geom::proximity
```

## 32.7 Complexity Summary

| Structure | Build | Query (NN) | Query (Range) | Space |
|-----------|-------|-----------|--------------|-------|
| k-d tree | *O*(*n* log *n*) | *O*(log *n*) avg | *O*(*√n* + *k*) | *O*(*n*) |
| R-tree | *O*(*n* log *n*) | *O*(log *n*) | *O*(log *n* + *k*) | *O*(*n*) |
| LSH | *O*(*n*) | sub-linear (approx) | — | *O*(*n*) |
| Range tree (2D) | *O*(*n* log *n*) | — | *O*(log² *n* + *k*) | *O*(*n* log *n*) |

## References

1. Bentley, J. L. (1975). "Multidimensional binary search trees used for associative searching." *Communications of the ACM*, 18(9), 509-517.
2. Guttman, A. (1984). "R-trees: A dynamic index structure for spatial searching." *Proc. ACM SIGMOD*, 47-57.
3. Indyk, P., & Motwani, R. (1998). "Approximate nearest neighbors: Towards removing the curse of dimensionality." *Proc. 30th ACM STOC*, 604-613.
4. Arya, S., Mount, D. M., Netanyahu, N. S., Silverman, R., & Wu, A. Y. (1998). "An optimal algorithm for approximate nearest neighbor searching." *Journal of the ACM*, 45(6), 891-923.
5. Samet, H. (2006). *Foundations of Multidimensional and Metric Data Structures*. Morgan Kaufmann.
