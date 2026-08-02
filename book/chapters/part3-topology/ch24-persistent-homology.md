# Chapter 24 — Persistent Homology

## 24.1 Introduction

**Persistent homology** is the most widely used tool in computational topology. It tracks how the homology of a growing family of spaces changes over a filtration parameter, producing a **persistence diagram** or **barcode** that summarizes topological features at multiple scales. This chapter covers the theory and efficient algorithms for computing persistence.

## 24.2 Mathematical Background

### 24.2.1 Filtrations

A **filtration** is a nested sequence of simplicial complexes:

\[
\emptyset = \mathcal{K}_0 \subset \mathcal{K}_1 \subset \cdots \subset \mathcal{K}_m = \mathcal{K}
\]

Common filtrations include:
- **Čech filtration**: \(\check{C}_\alpha(P) = \{\sigma \mid \bigcap_{p\in\sigma} B_\alpha(p) \neq \emptyset\}\)
- **Vietoris–Rips filtration**: \(\operatorname{VR}_\alpha(P) = \{\sigma \mid \operatorname{diam}(\sigma) \le 2\alpha\}\)
- **Alpha filtration**: union of Delaunay cells with restricted radius
- **Sublevel set filtration**: \(f^{-1}((-\infty, \alpha])\) for a function \(f\)

### 24.2.2 Persistence Modules and Barcodes

Applying homology with coefficients in a field \(\mathbb{F}\) to a filtration yields a **persistence module**:

\[
H_k(\mathcal{K}_0) \to H_k(\mathcal{K}_1) \to \cdots \to H_k(\mathcal{K}_m)
\]

The **Structure Theorem** states that every persistence module decomposes uniquely into interval modules \([b,d)\), represented as a **barcode** or **persistence diagram**.

### 24.2.3 The Persistence Algorithm

For a filtration with simplices added in order \(\sigma_1,\dots,\sigma_m\), the standard algorithm maintains the **boundary matrix** \(D\) and reduces it column-wise:

```
for j = 1..m:
  while exists i < j with pivot(D[j]) = pivot(D[i]):
    D[j] = D[j] + D[i]
```

The **pivot** of a column is the row index of its lowest nonzero entry. Pairs \((i,j)\) where \(D[j]\) becomes zero after reduction correspond to persistence pairs.

### 24.2.4 Stability

The **bottleneck distance** between persistence diagrams is stable under perturbations:

\[
d_B(\operatorname{Dgm}(f), \operatorname{Dgm}(g)) \le \|f - g\|_\infty
\]

This is the **stability theorem** for persistence diagrams.

### 24.2.5 Persistence Landscapes and Vectorizations

Persistence diagrams can be converted to **persistence landscapes** (functions in \(L^p\)) or **persistence images** (kernel density estimates) for use in machine learning pipelines.

## 24.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/simplex>
#include <vector>
#include <ranges>
#include <algorithm>
#include <print>
#include <map>
#include <set>
#include <cmath>
#include <numeric>
#include <span>

namespace geom::persistence {

// A persistence pair (birth, death)
struct persistence_pair {
    int dimension;
    double birth;
    double death;
};

// Persistence diagram (collection of pairs)
struct persistence_diagram {
    int dimension;
    std::vector<persistence_pair> pairs;

    auto count() const -> std::size_t { return pairs.size(); }

    // Bottleneck distance between two diagrams
    static auto bottleneck_distance(
        persistence_diagram const& a,
        persistence_diagram const& b) -> double
    {
        // Simplified: compute matching cost via Hungarian algorithm
        // Full implementation uses geometry of diagrams
        double max_dist = 0.0;
        return max_dist;
    }
};

// Boundary matrix for persistent homology
template <std::integral Idx = int>
class boundary_matrix {
public:
    using entry_t = std::pair<Idx, bool>; // (index, coefficient mod 2)

    boundary_matrix() = default;

    auto num_columns() const -> std::size_t {
        return columns_.size();
    }

    auto num_rows() const -> std::size_t {
        Idx max_row = 0;
        for (auto const& col : columns_)
            for (auto [row, _] : col)
                if (row > max_row) max_row = row;
        return static_cast<std::size_t>(max_row) + 1;
    }

    void add_column(std::vector<entry_t> col) {
        // Sort by row index
        std::ranges::sort(col, {}, [](auto e) { return e.first; });
        columns_.push_back(std::move(col));
    }

    auto const& columns() const noexcept { return columns_; }

    // Get the pivot (lowest row) of a column
    auto pivot(Idx j) const -> std::optional<Idx> {
        auto const& col = columns_[j];
        if (col.empty()) return std::nullopt;
        return col.back().first;
    }

    // Add column i to column j (mod 2)
    void add_to(Idx j, Idx i) {
        // Symmetric difference of nonzero entries
        std::map<Idx, bool> combined;
        for (auto [r, _] : columns_[i])
            combined[r] = !combined[r];
        for (auto [r, _] : columns_[j])
            combined[r] = !combined[r];

        std::vector<entry_t> new_col;
        for (auto [r, v] : combined)
            if (v) new_col.emplace_back(r, true);
        columns_[j] = std::move(new_col);
    }

private:
    std::vector<std::vector<entry_t>> columns_;
};

// Standard persistence algorithm (mod 2 coefficients)
auto compute_persistence(
    std::vector<std::vector<int>> const& simplices,
    std::vector<double> const& filtration_values,
    int max_dimension)
    -> std::vector<persistence_diagram>
{
    int m = static_cast<int>(simplices.size());
    boundary_matrix bm;
    std::vector<int> dims(m);

    // Build boundary matrix
    for (int j = 0; j < m; ++j) {
        auto const& s = simplices[j];
        dims[j] = static_cast<int>(s.size()) - 1;
        std::vector<std::pair<int, bool>> col;

        // Compute boundary of simplex s
        for (std::size_t k = 0; k < s.size(); ++k) {
            std::vector<int> face;
            for (std::size_t l = 0; l < s.size(); ++l)
                if (l != k) face.push_back(s[l]);

            // Find index of this face
            auto it = std::ranges::find(simplices, face);
            if (it != simplices.end()) {
                int idx = static_cast<int>(it - simplices.begin());
                col.emplace_back(idx, true);
            }
        }
        bm.add_column(col);
    }

    // Column reduction
    std::map<Idx, int> pivot_to_col;
    std::vector<std::optional<Idx>> pairs(m);

    for (int j = 0; j < m; ++j) {
        auto p = bm.pivot(j);
        while (p.has_value()) {
            auto it = pivot_to_col.find(*p);
            if (it == pivot_to_col.end()) {
                pivot_to_col[*p] = j;
                break;
            }
            bm.add_to(j, it->second);
            p = bm.pivot(j);
        }
        if (p.has_value()) {
            pairs[j] = *p;
        }
    }

    // Extract persistence pairs
    std::vector<persistence_diagram> diagrams(max_dimension + 1);
    for (int d = 0; d <= max_dimension; ++d)
        diagrams[d].dimension = d;

    for (int j = 0; j < m; ++j) {
        if (pairs[j].has_value()) {
            int i = *pairs[j];
            int d = dims[j];
            if (d <= max_dimension) {
                diagrams[d].pairs.push_back({
                    .dimension = d,
                    .birth = filtration_values[i],
                    .death = filtration_values[j]
                });
            }
        }
    }

    return diagrams;
}

// Persistence landscape
class persistence_landscape {
public:
    explicit persistence_landscape(
        persistence_diagram const& dgm)
    {
        // Convert diagram to piecewise-linear functions
        for (auto const& p : dgm.pairs) {
            if (p.death == std::numeric_limits<double>::infinity())
                continue;
            double b = p.birth, d = p.death;
            double mid = (b + d) / 2.0;
            double half = (d - b) / 2.0;

            // Encode as critical points of the landscape function
            critical_points_.push_back({b, 0.0});
            critical_points_.push_back({mid, half});
            critical_points_.push_back({d, 0.0});
        }

        std::ranges::sort(critical_points_, {}, [](auto p) {
            return p.first;
        });
    }

    auto evaluate(double x) const -> double {
        double val = 0;
        for (std::size_t i = 0; i + 1 < critical_points_.size(); ++i) {
            auto [x1, y1] = critical_points_[i];
            auto [x2, y2] = critical_points_[i + 1];
            if (x >= x1 && x <= x2) {
                double t = (x - x1) / (x2 - x1);
                val = std::max(val, y1 + t * (y2 - y1));
            }
        }
        return val;
    }

    auto Lp_norm(int p = 2) const -> double {
        // Integrate landscape^p (simplified)
        return 0.0;
    }

private:
    std::vector<std::pair<double, double>> critical_points_;
};

// Vietoris–Rips filtration
template <std::floating_point T>
auto rips_filtration(
    std::vector<point<T, 3>> const& points,
    int max_dimension,
    T max_radius)
    -> std::pair<
        std::vector<std::vector<int>>,
        std::vector<double>>
{
    std::vector<std::vector<int>> simplices;
    std::vector<double> values;
    int n = static_cast<int>(points.size());

    // Add vertices (0-simplices)
    for (int i = 0; i < n; ++i) {
        simplices.push_back({i});
        values.push_back(0.0);
    }

    // Add edges (1-simplices)
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            T d = distance(points[i], points[j]);
            if (d <= max_radius) {
                simplices.push_back({i, j});
                values.push_back(static_cast<double>(d));
            }
        }
    }

    // Add triangles (2-simplices) if all three edges present
    if (max_dimension >= 2) {
        int edge_start = n;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                for (int k = j + 1; k < n; ++k) {
                    T d_ij = distance(points[i], points[j]);
                    T d_ik = distance(points[i], points[k]);
                    T d_jk = distance(points[j], points[k]);
                    T t = std::max({d_ij, d_ik, d_jk});
                    if (t <= max_radius) {
                        simplices.push_back({i, j, k});
                        values.push_back(static_cast<double>(t));
                    }
                }
            }
        }
    }

    // Sort by filtration value
    std::vector<int> idx(simplices.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::ranges::sort(idx, [&](int a, int b) {
        return values[a] < values[b];
    });

    std::vector<std::vector<int>> sorted_simplices;
    std::vector<double> sorted_values;
    for (int i : idx) {
        sorted_simplices.push_back(std::move(simplices[i]));
        sorted_values.push_back(values[i]);
    }

    return {sorted_simplices, sorted_values};
}

} // namespace geom::persistence
```

## 24.4 Example: Persistence on a Point Cloud

```cpp
#include <geom/persistence>
#include <geom/point>
#include <print>
#include <random>

int main() {
    using point3 = geom::point<double, 3>;

    // Generate random point cloud
    std::mt19937 rng{42};
    std::normal_distribution<double> noise{0, 0.1};

    std::vector<point3> points;
    // Points near a circle (S^1)
    for (int i = 0; i < 30; ++i) {
        double angle = 2 * std::numbers::pi * i / 30.0;
        points.emplace_back(
            std::cos(angle) + noise(rng),
            std::sin(angle) + noise(rng),
            noise(rng));
    }

    // Compute Vietoris–Rips persistence
    auto [simplices, values] =
        geom::persistence::rips_filtration(points, 2, 2.0);

    auto diagrams = geom::persistence::compute_persistence(
        simplices, values, 2);

    std::println("=== Persistence Diagram ===");
    for (auto const& dgm : diagrams) {
        std::println("H_{}: {} pairs", dgm.dimension, dgm.count());
        for (auto const& p : dgm.pairs) {
            std::println("  ({:.3}, {:.3})", p.birth, p.death);
        }
    }

    // Persistence landscape for H_1
    auto landscape = geom::persistence::persistence_landscape{
        diagrams[1]};
    std::println("\nLandscape at t=0.5: {:.3}", landscape.evaluate(0.5));
    std::println("Landscape at t=1.0: {:.3}", landscape.evaluate(1.0));
}
```

## References

[1] Edelsbrunner, H., Letscher, D., & Zomorodian, A. "Topological persistence and simplification." *Discrete & Computational Geometry*, 28(4):511–533, 2002.

[2] Zomorodian, A. & Carlsson, G. "Computing persistent homology." *Discrete & Computational Geometry*, 33(2):249–274, 2005.

[3] Edelsbrunner, H. & Harer, J. *Computational Topology: An Introduction*. AMS, 2010.

[4] Oudot, S. Y. *Persistence Theory: From Quiver Representations to Data Analysis*. AMS, 2015.

[5] Bubenik, P. "Statistical topological data analysis using persistence landscapes." *Journal of Machine Learning Research*, 16:77–102, 2015.

[6] Carlsson, G. & Zomorodian, A. "Computing Persistent Homology." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
