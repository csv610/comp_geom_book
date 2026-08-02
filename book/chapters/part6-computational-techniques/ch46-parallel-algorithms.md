# Chapter 46: Parallel Geometric Algorithms

## 46.1 Overview

Parallel geometric algorithms exploit multi-core CPUs, GPUs, and distributed systems to solve large-scale problems. The key challenge is that geometric dependencies are irregular and data-dependent, making load balancing and synchronization nontrivial.

## 46.2 Mathematical Background

Parallel models:

- **PRAM** (Parallel Random Access Machine): CRCW, CREW, EREW variants.
- **BSP** (Bulk Synchronous Parallel): Computation in supersteps with global synchronization barriers.
- **Work-depth model**: $W(n)$ total operations, $D(n)$ parallel depth (critical path). Brent's lemma: $O(W/p + D)$ time on $p$ processors.

Fundamental parallel geometric results:

- **Parallel convex hull**: $O(\log n)$ depth, $O(n \log n)$ work (Reif & Sen).
- **Parallel range tree**: $O(\log n)$ query in $O(\log^{d-1} n)$ work.
- **Parallel Delaunay triangulation**: Divide-and-conquer with $O(n)$ work and $O(\log n)$ depth.
- **GPU-based spatial indexing**: Parallel BVH construction in $O(n \log n)$ with Morton codes.

## 46.3 Parallel Construction of a Bounding Volume Hierarchy with Morton Codes

```cpp
#include <geom/point3.h>
#include <geom/aabb.h>
#include <vector>
#include <algorithm>
#include <execution>
#include <bit>
#include <span>
#include <ranges>
#include <cstdint>

namespace geom {

template <std::floating_point T>
class ParallelBVH {
public:
    using AABB = Box<T, 3>;
    using Point = Point3<T>;

    ParallelBVH(std::span<const Triangle3<T>> triangles)
        : tris_{triangles.begin(), triangles.end()}
    {
        build();
    }

private:
    struct MortonNode {
        uint64_t code;
        size_t idx;
    };

    void build() {
        auto const n = tris_.size();
        if (n == 0) return;

        // 1. Compute centroids and bounding box
        AABB global_box;
        std::vector<Point> centroids(n);
        for (auto const& [i, tri] : tris_ | std::views::enumerate) {
            auto c = tri.centroid();
            centroids[i] = c;
            global_box = merge(global_box, tri.aabb());
        }

        // 2. Parallel Morton code encoding
        std::vector<MortonNode> nodes(n);
        auto inv_size = global_box.size().inv();
        std::transform(std::execution::par_unseq,
                       centroids.begin(), centroids.end(),
                       nodes.begin(),
                       [&, inv_size](Point const& c) {
                           auto scaled = (c - global_box.min).cwise_mul(inv_size);
                           return MortonNode{morton_code(scaled, 10), size_t(&c - centroids.data())};
                       });

        // 3. Parallel sort by Morton code (Z-order curve)
        std::sort(std::execution::par, nodes.begin(), nodes.end(),
                  [](auto const& a, auto const& b) { return a.code < b.code; });

        // 4. Build hierarchy bottom-up in parallel
        nodes_ = std::move(nodes);
        internal_nodes_.resize(2 * n);
        build_hierarchy_parallel(0, n);
    }

    static uint64_t morton_code(Point const& p, int bits) {
        // Expand 3D coordinate to Z-order (21 bits each for 63-bit code)
        auto expand = [bits](T val) -> uint64_t {
            // Clamp to [0, 1], scale to [0, 2^bits - 1]
            int64_t v = static_cast<int64_t>(std::clamp(val, T{0}, T{1})
                                             * (1 << bits));
            uint64_t x = v & ((1ull << bits) - 1);
            x = (x | (x << 32)) & 0x1f00000000ffff;
            x = (x | (x << 16)) & 0x1f0000ff0000ff;
            x = (x | (x << 8))  & 0x100f00f00f00f00f;
            x = (x | (x << 4))  & 0x10c30c30c30c30c3;
            x = (x | (x << 2))  & 0x1249249249249249;
            return x;
        };
        return expand(p.x) | (expand(p.y) << 1) | (expand(p.z) << 2);
    }

    void build_hierarchy_parallel(size_t start, size_t end);

    std::vector<Triangle3<T>> tris_;
    std::vector<MortonNode> nodes_;
    std::vector<AABB> internal_nodes_;
};

} // namespace geom
```

## 46.4 Parallel Convex Hull (Quickhull Variant)

```cpp
namespace geom {

template <std::floating_point T>
class ParallelConvexHull3D {
public:
    using Point = Point3<T>;

    explicit ParallelConvexHull3D(std::vector<Point> pts) : pts_{std::move(pts)} {}

    auto compute() -> std::vector<Point> {
        // 1. Find extreme points (parallel reduction)
        auto extremes = find_extremes_parallel();
        // 2. Create initial simplex
        // 3. Process faces in parallel work queue
        std::vector<Point> hull;
        build_hull_parallel(extremes, hull);
        return hull;
    }

private:
    auto find_extremes_parallel() -> std::array<Point, 6> {
        std::array<Point, 6> extremes;
        std::array ops = {
            [](Point const& a, Point const& b) { return a.x < b.x ? a : b; },
            [](Point const& a, Point const& b) { return a.x > b.x ? a : b; },
            [](Point const& a, Point const& b) { return a.y < b.y ? a : b; },
            [](Point const& a, Point const& b) { return a.y > b.y ? a : b; },
            [](Point const& a, Point const& b) { return a.z < b.z ? a : b; },
            [](Point const& a, Point const& b) { return a.z > b.z ? a : b; },
        };
        // Use parallel reduce with each comparator
        for (auto i = 0uz; i < ops.size(); ++i) {
            extremes[i] = std::reduce(std::execution::par_unseq,
                                      pts_.begin(), pts_.end(),
                                      pts_[0], ops[i]);
        }
        return extremes;
    }

    void build_hull_parallel(std::array<Point, 6> const& extremes,
                             std::vector<Point>& hull);

    std::vector<Point> pts_;
};

} // namespace geom
```

## 46.5 Parallel Range Queries

Using a parallel range tree, queries can be processed in batches. For batch queries, each node dispatches subqueries to children via parallel task spawning:

```cpp
namespace geom {

template <std::floating_point T>
class ParallelRangeTree {
public:
    using Point = Point2<T>;

    ParallelRangeTree(std::span<const Point> points) {
        pts_.assign(points.begin(), points.end());
        root_ = build_tree(pts_);
    }

    void batch_query(std::span<Box2<T> const> queries,
                     std::span<std::vector<size_t>> results) const {
        std::vector<size_t> idx(queries.size());
        std::iota(idx.begin(), idx.end(), 0);

        // Process queries in parallel, each traversing the tree
        std::for_each(std::execution::par, idx.begin(), idx.end(),
            [&](size_t i) {
                query(root_.get(), queries[i], results[i]);
            });
    }

private:
    struct Node;
    void query(Node const* node, Box2<T> const& q, std::vector<size_t>& out) const;

    std::vector<Point> pts_;
    std::unique_ptr<Node> root_;
};

} // namespace geom
```

## 46.6 References

1. Reif, J.H., Sen, S.: Optimal parallel randomized algorithms for convex hull and planar point location. SIAM J. Comput. 21(3), 466–485 (1992).
2. Blelloch, G.E., Miller, G.L., Talmor, D.: Developing a practical projection-based parallel Delaunay algorithm. In: Proc. 12th ACM SCG, pp. 186–195 (1996).
3. Lauterbach, C., Garland, M., Sengupta, S., Luebke, D., Manocha, D.: Fast BVH construction on GPUs. In: Proc. Eurographics, pp. 375–384 (2009).
4. Amenta, N., Bern, M., Kamvysselis, M.: A new Voronoi-based surface reconstruction algorithm. In: Proc. SIGGRAPH, pp. 415–421 (1998).
5. Karypis, G., Kumar, V.: A fast and high quality multilevel scheme for partitioning irregular graphs. SIAM J. Sci. Comput. 20(1), 359–392 (1998).
6. Sun, Y., Bader, D.A.: A parallel algorithm for computing the Delaunay triangulation of a set of points using a GPU. In: Proc. PPSC (2007).
