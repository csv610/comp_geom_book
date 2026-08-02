# Chapter 68: LEDA and CGAL

## 68.1 Introduction

LEDA (Library of Efficient Data types and Algorithms) and CGAL (Computational Geometry Algorithms Library) are the two major libraries for computational geometry. This chapter surveys their design, capabilities, and how to use them from C++23.

## 68.2 LEDA

LEDA was developed at the Max Planck Institute for Informatics starting in the 1980s. It provides:

- **Data types**: lists, stacks, queues, graphs, dictionaries, priority queues
- **Geometric types**: points, lines, segments, polygons, planes, rational numbers
- **Algorithms**: convex hull, Delaunay triangulation, line segment intersection, minimum spanning tree
- **Graph algorithms**: shortest path, planarity testing, maximum flow, matching

### 68.2.1 The LEDA Number Type

LEDA's `leda_real` provides exact rational arithmetic with `sqrt`, enabling robust geometric predicates.

## 68.3 CGAL

CGAL is the modern standard for computational geometry in C++. It uses a **kernel**-based architecture with compile-time policy selection.

### 68.3.1 Kernel Architecture

CGAL provides multiple kernels offering different trade-offs:

| Kernel | Arithmetic | Speed | Robustness |
|--------|-----------|-------|------------|
| `CGAL::Cartesian<double>` | IEEE double | Fastest | Not robust |
| `CGAL::Exact_predicates_exact_constructions_kernel` (EPEC) | Gmpq + filtered | Moderate | Fully robust |
| `CGAL::Exact_predicates_inexact_constructions_kernel` (EPIC) | Filtered + double | Fast | Predicates exact, constructions not |

### 68.3.2 Key CGAL Modules

- **2D/3D triangulations**: Delaunay, regular, constrained
- **Arrangements**: 2D arrangements of curves
- **Polygon mesh processing**: boolean operations, simplification, remeshing
- **Surface reconstruction**: from point clouds
- **Alpha shapes**: shape reconstruction
- **AABB tree**: fast intersection queries
- **Minkowski sum**: convolution of polygons

## 68.4 C++23 Interoperability

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polygon>
#include <geom/convex_hull>
// CGAL headers
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Boolean_set_operations_2.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits.h>
#include <CGAL/AABB_triangle_primitive.h>
#include <vector>
#include <print>
#include <concepts>
#include <span>
#include <ranges>

// Alias for CGAL kernel
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Point_2 = K::Point_2;
using Segment_2 = K::Segment_2;
using Triangle_3 = K::Triangle_3;

namespace geom {

// Adapter: convert between geom::point and CGAL point
template <std::floating_point T>
Point_2 to_cgal(const point<T, 2>& p) {
    return Point_2{
        static_cast<double>(p.x()),
        static_cast<double>(p.y())
    };
}

template <std::floating_point T>
point<T, 2> from_cgal(const Point_2& p) {
    return {
        static_cast<T>(p.x()),
        static_cast<T>(p.y())
    };
}

// Convex hull using CGAL
template <std::floating_point T>
std::vector<point<T, 2>> convex_hull_cgal(std::span<const point<T, 2>> pts) {
    std::vector<Point_2> cgal_pts;
    cgal_pts.reserve(pts.size());
    for (const auto& p : pts)
        cgal_pts.push_back(to_cgal(p));

    std::vector<Point_2> result;
    CGAL::convex_hull_2(cgal_pts.begin(), cgal_pts.end(),
                        std::back_inserter(result));

    std::vector<point<T, 2>> out;
    out.reserve(result.size());
    for (const auto& p : result)
        out.push_back(from_cgal<T>(p));
    return out;
}

// Delaunay triangulation using CGAL (with C++23 ranges adaptation)
template <std::floating_point T>
class delaunay_cgal {
    CGAL::Delaunay_triangulation_2<K> dt_;
    std::vector<point<T, 2>> points_;

public:
    explicit delaunay_cgal(std::span<const point<T, 2>> pts)
        : points_(pts.begin(), pts.end()) {
        for (const auto& p : pts)
            dt_.insert(to_cgal(p));
    }

    // Get all edges as pairs of point indices
    auto edges() const {
        std::vector<std::pair<int, int>> result;
        for (auto e = dt_.finite_edges_begin();
                  e != dt_.finite_edges_end(); ++e) {
            auto v1 = e->first->vertex((e->second + 1) % 3);
            auto v2 = e->first->vertex((e->second + 2) % 3);
            // Find indices (simplified — requires mapping)
        }
        return result;
    }

    // Query nearest neighbor
    int nearest_neighbor(const point<T, 2>& q) const {
        auto cgal_q = to_cgal(q);
        auto nearest = dt_.nearest_vertex(cgal_q);
        // Find index of nearest vertex
        return 0;  // placeholder
    }
};

// Polygon boolean operations using CGAL
template <std::floating_point T>
polygon<T> polygon_union_cgal(
    const polygon<T>& p1,
    const polygon<T>& p2
) {
    // Convert to CGAL polygons
    CGAL::Polygon_2<K> cgal_p1, cgal_p2;
    auto add_vertex = [&](CGAL::Polygon_2<K>& cp, const point<T, 2>& pt) {
        cp.push_back(to_cgal(pt));
    };
    for (const auto& v : p1.vertices()) add_vertex(cgal_p1, v);
    for (const auto& v : p2.vertices()) add_vertex(cgal_p2, v);

    // Compute union
    std::vector<CGAL::Polygon_with_holes_2<K>> result;
    CGAL::join(cgal_p1, cgal_p2, std::back_inserter(result));

    // Convert back (simplified: return outer boundary of first result)
    if (result.empty()) return polygon<T>{};
    auto r = result[0].outer_boundary();

    std::vector<point<T, 2>> verts;
    for (auto v = r.vertices_begin(); v != r.vertices_end(); ++v)
        verts.push_back(from_cgal<T>(*v));
    return polygon<T>{std::move(verts)};
}

// AABB tree for ray-triangle intersection using CGAL
template <std::floating_point T>
class aabb_tree_cgal {
    using Triangle = K::Triangle_3;
    using Primitive = CGAL::AABB_triangle_primitive<K, std::vector<Triangle>::iterator>;
    using Traits = CGAL::AABB_traits<K, Primitive>;
    using Tree = CGAL::AABB_tree<Traits>;

    std::vector<Triangle> triangles_;
    Tree tree_;

public:
    aabb_tree_cgal(std::span<const point<T, 3>> verts,
                   std::span<const std::array<int, 3>> tris) {
        for (const auto& t : tris) {
            auto a = K::Point_3(verts[t[0]].x(), verts[t[0]].y(), verts[t[0]].z());
            auto b = K::Point_3(verts[t[1]].x(), verts[t[1]].y(), verts[t[1]].z());
            auto c = K::Point_3(verts[t[2]].x(), verts[t[2]].y(), verts[t[2]].z());
            triangles_.push_back(Triangle(a, b, c));
        }
        tree_.insert(triangles_.begin(), triangles_.end());
        tree_.build();
    }

    // Ray intersection query
    struct hit_info {
        int triangle_index;
        point<T, 3> intersection;
        T distance;
    };

    std::optional<hit_info> first_intersection(const ray<T, 3>& r) const {
        auto cgal_origin = K::Point_3(r.origin().x(), r.origin().y(), r.origin().z());
        auto cgal_dir = K::Vector_3(r.direction().x(), r.direction().y(), r.direction().z());
        auto cgal_ray = K::Ray_3(cgal_origin, cgal_dir);

        auto intersection = tree_.first_intersection(cgal_ray);
        if (!intersection) return std::nullopt;

        // Process intersection (simplified)
        if (auto pt = boost::get<K::Point_3>(&*intersection)) {
            return hit_info{
                .triangle_index = -1,
                .intersection = {static_cast<T>(pt->x()),
                                 static_cast<T>(pt->y()),
                                 static_cast<T>(pt->z())},
                .distance = distance(r.origin(), from_cgal<T>(*pt))
            };
        }
        return std::nullopt;
    }
};

// LEDA-style graph adapter (simplified)
// LEDA was the precursor; CGAL is the modern replacement.
// This example shows LEDA-like interface wrapping CGAL.
template <typename T>
class leda_style_graph {
    // LEDA's graph type uses node/edge arrays
    // Modern C++23: we can provide a similar API with std::unordered_map
    struct node {
        int id;
        T data;
    };
    struct edge {
        int source, target;
        T data;
    };

    std::vector<node> nodes_;
    std::vector<edge> edges_;
    std::vector<std::vector<int>> adj_;

public:
    int new_node(T data = {}) {
        int id = static_cast<int>(nodes_.size());
        nodes_.push_back({id, data});
        adj_.emplace_back();
        return id;
    }

    int new_edge(int u, int v, T data = {}) {
        int id = static_cast<int>(edges_.size());
        edges_.push_back({u, v, data});
        adj_[u].push_back(v);
        adj_[v].push_back(u);
        return id;
    }

    auto neighbors(int v) const -> std::span<const int> {
        return adj_[v];
    }

    // BFS (LEDA-like naming)
    std::vector<int> breadth_first_search(int start) const {
        std::vector<int> order;
        std::vector<bool> visited(nodes_.size(), false);
        std::queue<int> q;
        q.push(start);
        visited[start] = true;

        while (!q.empty()) {
            int v = q.front(); q.pop();
            order.push_back(v);
            for (int w : adj_[v]) {
                if (!visited[w]) {
                    visited[w] = true;
                    q.push(w);
                }
            }
        }
        return order;
    }
};

// Benchmark: CGAL vs. custom kernel
template <std::floating_point T>
void benchmark_cgal_vs_custom(int n = 100000) {
    auto pts = random_points<T, 2>(n);

    auto t1 = std::chrono::high_resolution_clock::now();
    auto hull_custom = convex_hull(pts);
    auto t2 = std::chrono::high_resolution_clock::now();

    auto hull_cgal = convex_hull_cgal(pts);
    auto t3 = std::chrono::high_resolution_clock::now();

    auto ms_custom = std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t1).count();
    auto ms_cgal   = std::chrono::duration_cast<std::chrono::milliseconds>(t3 - t2).count();

    std::println("Convex hull of {} points:", n);
    std::println("  Custom: {} ms ({} hull vertices)", ms_custom, hull_custom.size());
    std::println("  CGAL:   {} ms ({} hull vertices)", ms_cgal, hull_cgal.size());
}

} // namespace geom
```

## 68.5 Choosing a Library

| Factor | LEDA | CGAL |
|--------|------|------|
| **License** | Commercial (free for research) | Open source (GPL / commercial) |
| **Kernel flexibility** | Fixed number types | Policy-based kernels |
| **Algorithm coverage** | Broad graphs + geometry | Broader geometry |
| **C++ standard** | Pre-C++11 | C++17/20 |
| **Active development** | Maintenance only | Active |
| **Documentation** | Comprehensive books | Manual + examples |

## 68.6 Best Practices

1. **Use EPIC kernel** when constructions are not needed (predicates only)
2. **Use EPEC kernel** when exactness is required (boolean ops, arrangements)
3. **Avoid `Cartesian<double>`** for anything beyond exploration
4. **Use filtered kernels** (`Exact_predicates_*`) — they're nearly as fast as double
5. **Use CGAL's `cpp20::` namespace** for C++20/23 interoperability features
6. **Prefer CGAL's `Range` return types** with C++23 `std::views` for lazy computation

## References

1. Mehlhorn, K., Näher, S. *LEDA: A Platform for Combinatorial and Geometric Computing*. Cambridge University Press, 1999.
2. CGAL Project. *CGAL User and Reference Manual*. https://doc.cgal.org/latest/Manual/index.html
3. Fabri, A. et al. On the design of CGAL, the Computational Geometry Algorithms Library. *Software: Practice and Experience* 30(11):1167–1202, 2000.
4. Kettner, L., Schömer, E. Robust geometric computing. In *CGAL Manual*, 2024.
