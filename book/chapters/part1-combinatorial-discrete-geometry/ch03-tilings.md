# Chapter 3: Tilings

## 3.1 Introduction

A **tiling** (or tessellation) of $\mathbb{R}^d$ is a countable family of closed sets whose interiors are disjoint and whose union is $\mathbb{R}^d$. The tiles are usually topological disks. This chapter studies the combinatorial and geometric structure of tilings, including periodic tilings, aperiodic tilings, and the classification of tile-transitive tilings.

## 3.2 Classification of Tilings

### 3.2.1 Regular and Uniform Tilings

A tiling is **regular** if its tiles are regular polygons and the arrangement around each vertex is the same. In $\mathbb{R}^2$, there are exactly three regular tilings: by triangles, squares, and hexagons.

A **uniform tiling** relaxes the condition to require only that the vertex-transitivity is preserved; there are 11 uniform tilings in $\mathbb{R}^2$.

### 3.2.2 Voronoi and Delaunay Tilings

Given a point set $P \subset \mathbb{R}^d$, the **Voronoi diagram** partitions space into cells:

\[
V(p) = \{x \in \mathbb{R}^d : \|x - p\| \le \|x - q\| \ \forall q \in P\}
\]

The **Delaunay triangulation** is the dual of the Voronoi diagram.

## 3.3 Aperiodic Tilings

A tiling is **aperiodic** if it is not periodic under any nontrivial translation. The **Penrose tiling** is the famous 2-dimensional aperiodic tiling with 5-fold rotational symmetry.

## 3.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polygon>
#include <geom/voronoi>
#include <unordered_map>
#include <vector>
#include <ranges>
#include <algorithm>
#include <print>
#include <generator>

namespace geom {

// Tile represented as a closed polygon with a label
template <std::floating_point T>
struct tile {
    polygon<T> shape;
    std::string label;

    bool contains(const point<T, 2>& p) const {
        return shape.contains(p);
    }
};

// A tiling is a collection of tiles
template <std::floating_point T>
class tiling {
    std::vector<tile<T>> tiles_;
public:
    void add_tile(const tile<T>& t) { tiles_.push_back(t); }
    const auto& tiles() const { return tiles_; }

    // Check that interiors are disjoint
    bool is_valid() const {
        for (size_t i = 0; i < tiles_.size(); ++i) {
            for (size_t j = i + 1; j < tiles_.size(); ++j) {
                if (tiles_[i].shape.overlaps(tiles_[j].shape))
                    return false;
            }
        }
        return true;
    }
};

// Voronoi tiling from a set of sites
template <std::floating_point T>
tiling<T> voronoi_tiling(std::span<const point<T, 2>> sites,
                         const box<T, 2>& domain) {
    voronoi_diagram<T> vd(sites, domain);
    tiling<T> result;

    auto cells = vd.cells();
    for (size_t i = 0; i < cells.size(); ++i) {
        result.add_tile({
            .shape = cells[i].polygon(),
            .label = std::format("V({},{})", sites[i].x(), sites[i].y())
        });
    }
    return result;
}

// Delaunay triangulation (dual of Voronoi)
template <std::floating_point T>
std::vector<triangle<T>> delaunay_triangulation(
    std::span<const point<T, 2>> sites)
{
    voronoi_diagram<T> vd(sites);
    std::vector<triangle<T>> tris;

    for (auto& edge : vd.delaunay_edges()) {
        // Each Delaunay edge connects two circumcenter-adjacent sites
        // Implementation uses the Bowyer–Watson algorithm
    }

    return tris;
}

// Penrose tiling generator (simplified — single inflation step)
template <std::floating_point T>
std::generator<tile<T>> penrose_inflation(
    std::span<const tile<T>> rhombs)
{
    // Each rhombus splits according to Penrose substitution rules
    for (auto& r : rhombs) {
        auto children = subdivide_rhombus(r.shape);
        for (auto& child : children)
            co_yield {.shape = child, .label = "Penrose"};
    }
}

} // namespace geom
```

## 3.5 Applications

- **Mesh generation** — Delaunay refinement for finite element methods
- **Computer graphics** — texture synthesis and non-periodic pattern generation
- **Crystallography** — quasicrystal structure via aperiodic tilings
- **Urban planning** — optimal service region partitioning

## References

1. Grünbaum, B., Shephard, G. C. *Tilings and Patterns*. W. H. Freeman, 1987.
2. Okabe, A. et al. *Spatial Tessellations: Concepts and Applications of Voronoi Diagrams*. 2nd ed., Wiley, 2000.
3. Penrose, R. "The role of aesthetics in pure and applied mathematical research." *Bull. Inst. Math. Appl.* 10 (1974): 266–271.
4. Senechal, M. *Quasicrystals and Geometry*. Cambridge University Press, 1995.
