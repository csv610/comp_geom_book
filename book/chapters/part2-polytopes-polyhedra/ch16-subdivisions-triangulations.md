# Chapter 16 — Subdivisions and Triangulations

## 16.1 Introduction

A **subdivision** of a set \(S\subseteq\mathbb{R}^d\) is a decomposition of \(S\) into finitely many closed cells with disjoint interiors whose union is \(S\). **Triangulations** are subdivisions where every cell is a simplex. This chapter covers Delaunay triangulations, regular triangulations, and the computational machinery for constructing and manipulating them.

## 16.2 Mathematical Background

### 16.2.1 Simplicial Complexes

An abstract **simplicial complex** \(\mathcal{K}\) on a vertex set \(V\) is a collection of finite subsets of \(V\) closed under taking subsets. A set \(\sigma\in\mathcal{K}\) with \(|\sigma|=k+1\) is a \(k\)-**simplex**. The **geometric realization** maps abstract simplices to convex hulls of affinely independent points in ℝ^d.

### 16.2.2 Triangulations of Point Sets

A **triangulation** of a point set \(P\subset\mathbb{R}^d\) is a simplicial complex whose vertex set is \(P\) and whose union is the convex hull of \(P\). 

### 16.2.3 Delaunay Triangulation

The **Delaunay triangulation** \(\operatorname{Del}(P)\) is the dual of the Voronoi diagram: a simplex \(\sigma\) belongs to \(\operatorname{Del}(P)\) iff its circumsphere contains no points of \(P\) in its interior. In ℝ^d, the Delaunay triangulation maximizes the minimum angle among all triangulations of \(P\).

### 16.2.4 Regular Triangulations

A **regular triangulation** (or weighted Delaunay triangulation) lifts points to ℝ^{d+1} with weights \(w_i\):

\[
\tilde{p}_i = (p_i, \|p_i\|^2 - w_i) \in \mathbb{R}^{d+1}
\]

The projection of the lower convex hull of \(\{\tilde{p}_i\}\) to ℝ^d yields a regular triangulation.

### 16.2.5 Flip Algorithms

The **incremental flip algorithm** inserts points one by one and restores the Delaunay property via bistellar flips. In 2D, a flip replaces two triangles sharing an edge with two different triangles.

## 16.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/point>
#include <geom/simplex>
#include <geom/triangulation>
#include <geom/predicates>
#include <vector>
#include <unordered_set>
#include <ranges>
#include <print>
#include <stack>

namespace geom {

// A d-simplex in a triangulation
template <std::floating_point T, int D>
struct simplex {
    using point_t = point<T, D>;
    std::array<int, D + 1> vertices;
    std::vector<int> neighbors; // adjacent simplices
};

// Delaunay triangulation
template <std::floating_point T, int D>
class delaunay_triangulation {
public:
    using point_t = point<T, D>;
    using simplex_t = simplex<T, D>;

    explicit delaunay_triangulation(
        std::vector<point_t> points)
        : points_{std::move(points)}
    {
        build();
    }

    auto const& simplices() const noexcept {
        return simplices_;
    }

    auto const& points() const noexcept {
        return points_;
    }

    auto simplex_count() const -> std::size_t {
        return simplices_.size();
    }

    // Locate the simplex containing a point
    auto locate(point_t const& p) const
        -> std::optional<int>
    {
        for (auto [i, s] : simplices_ | std::views::enumerate) {
            if (contains_simplex(s, p)) return static_cast<int>(i);
        }
        return std::nullopt;
    }

    // Check Delaunay condition for a simplex
    auto is_delaunay(simplex_t const& s) const -> bool {
        auto const& [a, b, c] = // for 2D case
            std::tie(points_[s.vertices[0]],
                     points_[s.vertices[1]],
                     points_[s.vertices[2]]);
        for (auto const& p : points_) {
            auto orient = orientation(a, b, c, p);
            if (orient > 0 && in_circle(a, b, c, p) > 0)
                return false;
        }
        return true;
    }

private:
    std::vector<point_t> points_;
    std::vector<simplex_t> simplices_;

    void build() {
        // Construct initial simplex large enough to contain all points
        // Insert points incrementally with flips
    }

    static auto orientation(point_t const&, point_t const&,
                            point_t const&, point_t const&) -> T;
    static auto in_circle(point_t const&, point_t const&,
                          point_t const&, point_t const&) -> T;
    static auto contains_simplex(simplex_t const&, point_t const&) -> bool;
};

// Regular triangulation with weights
template <std::floating_point T, int D>
class regular_triangulation {
public:
    using point_t = point<T, D>;

    struct weighted_point {
        point_t p;
        T weight;
    };

    explicit regular_triangulation(
        std::vector<weighted_point> wpoints)
        : wpoints_{std::move(wpoints)}
    {
        build();
    }

    auto simplex_count() const -> std::size_t {
        return simplices_.size();
    }

    // Check if a simplex is regular (lower convex hull facet)
    auto is_regular(int simplex_index) const -> bool {
        // Check that the lifted points form a lower hull facet
        return regular_check(simplices_[simplex_index]);
    }

private:
    std::vector<weighted_point> wpoints_;
    std::vector<simplex<T, D>> simplices_;

    void build() {
        // Lift to R^{d+1} and compute convex hull
    }

    static auto regular_check(simplex<T, D> const&) -> bool;
};

// Flip an edge in a 2D triangulation
auto flip_edge(
    auto& tri, int s1, int s2, int common_edge)
    -> void
{
    // Given two triangles sharing edge (i,j), replace with
    // triangles (i,k,l) and (j,l,k) where k,l are opposite vertices
}

// Concept for a triangulation type
template <typename T>
concept triangulation =
    requires(T const& t) {
        { t.simplex_count() } -> std::integral;
        { t.points() } -> std::ranges::range;
        { t.simplices() } -> std::ranges::range;
    };

} // namespace geom
```

## 16.4 Example: 2D Delaunay Triangulation

```cpp
#include <geom/triangulation>
#include <geom/point>
#include <print>
#include <random>

int main() {
    using point2d = geom::point<double, 2>;

    std::mt19937 rng{42};
    std::uniform_real_distribution<double> dist{0, 10};

    std::vector<point2d> points;
    for (int i = 0; i < 20; ++i)
        points.emplace_back(dist(rng), dist(rng));

    auto dt = geom::delaunay_triangulation<double, 2>{points};

    std::println("Points: {}", points.size());
    std::println("Simplices: {}", dt.simplex_count());

    // Locate which triangle contains (5, 5)
    auto hit = dt.locate(point2d{5, 5});
    if (hit)
        std::println("Point (5,5) is in simplex {}", *hit);
    else
        std::println("Point (5,5) is outside triangulation");
}
```

## 16.5 Example: Regular Triangulation

```cpp
#include <geom/triangulation>
#include <print>

int main() {
    using RT = geom::regular_triangulation<double, 2>;
    using wp = RT::weighted_point;

    std::vector<wp> wpoints = {
        {{0, 0}, 0.0},
        {{1, 0}, 0.0},
        {{0, 1}, 0.0},
        {{1, 1}, 0.5}, // lifted different weight
    };

    auto rt = RT{wpoints};
    std::println("Regular triangulation simplices: {}",
                 rt.simplex_count());
}
```

## References

[1] de Berg, M., Cheong, O., van Kreveld, M., & Overmars, M. *Computational Geometry: Algorithms and Applications*. 3rd ed., Springer, 2008.

[2] Edelsbrunner, H. *Geometry and Topology for Mesh Generation*. Cambridge University Press, 2001.

[3] Lee, D. T. & Schachter, B. J. "Two algorithms for constructing a Delaunay triangulation." *International Journal of Computer and Information Sciences*, 9(3):219–242, 1980.

[4] de Loera, J. A., Rambau, J., & Santos, F. *Triangulations: Structures for Algorithms and Applications*. Springer, 2010.

[5] Aurenhammer, F. "Voronoi Diagrams." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
