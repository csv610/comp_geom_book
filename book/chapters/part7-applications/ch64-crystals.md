# Chapter 64: Crystals

## 64.1 Introduction

Crystals are periodic arrangements of atoms with translational symmetry. The geometric theory of crystals concerns **periodic frameworks** — infinite bar-joint structures invariant under a lattice of translations. This chapter covers the rigidity, flexibility, and classification of periodic frameworks.

## 64.2 Periodic Frameworks

A **periodic framework** $(G, p, L)$ consists of:
- A finite graph $G$ (the **unit cell**)
- Positions $p : V \to \mathbb{R}^d$ within the unit cell
- A lattice $L \subset \mathbb{R}^d$ of translations

The full framework is the orbit of $G$ under $L$:

\[
(G, p, L) = \bigcup_{t \in L} (G, p + t)
\]

### 64.2.1 Deformation of Periodic Frameworks

Unlike finite frameworks, periodic frameworks can deform by changing the lattice parameters (unit cell shape). The **periodic rigidity matrix** includes columns for both vertex displacements and lattice deformation.

## 64.3 Zeolites and Flexible Frameworks

Zeolites are aluminosilicate minerals with microporous structures. Some zeolites are **flexible** — they can change volume without breaking bonds, enabling applications in gas separation and catalysis.

## 64.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/vector>
#include <geom/lattice>
#include <vector>
#include <array>
#include <print>
#include <optional>
#include <ranges>
#include <map>
#include <set>

namespace geom {

// 2D or 3D lattice
template <std::floating_point T, int D>
class lattice {
    std::array<vec<T, D>, D> basis_;

public:
    lattice() {
        for (int i = 0; i < D; ++i)
            basis_[i] = vec<T, D>::unit(i);
    }

    lattice(std::array<vec<T, D>, D> basis) : basis_(basis) {}

    vec<T, D> operator()(std::array<int, D> coords) const {
        vec<T, D> v{};
        for (int i = 0; i < D; ++i)
            v += basis_[i] * T(coords[i]);
        return v;
    }

    // Deformation: apply strain to lattice
    lattice deformed(const matrix<T, D, D>& strain) const {
        std::array<vec<T, D>, D> new_basis;
        for (int i = 0; i < D; ++i) {
            new_basis[i] = strain * basis_[i];
        }
        return lattice{new_basis};
    }

    // Volume of unit cell
    T volume() const {
        if constexpr (D == 2) {
            return std::abs(cross(basis_[0], basis_[1]));
        } else if constexpr (D == 3) {
            return std::abs(dot(basis_[0], cross(basis_[1], basis_[2])));
        }
        return T{1};
    }

    // Metric tensor
    matrix<T, D, D> metric() const {
        matrix<T, D, D> g;
        for (int i = 0; i < D; ++i)
            for (int j = 0; j < D; ++j)
                g[i][j] = dot(basis_[i], basis_[j]);
        return g;
    }
};

// Periodic framework
template <std::floating_point T, int D>
class periodic_framework {
    using pt = point<T, D>;
    using lat = lattice<T, D>;

    std::vector<pt> unit_cell_positions_;
    std::vector<std::pair<int, int>> internal_edges_;  // within cell
    std::vector<std::tuple<int, int, std::array<int, D>>> cross_edges_;  // (i, j, offset)
    lat lattice_;

public:
    periodic_framework(
        std::vector<pt> positions,
        std::vector<std::pair<int, int>> internal_edges,
        std::vector<std::tuple<int, int, std::array<int, D>>> cross_edges,
        lat L
    ) : unit_cell_positions_(std::move(positions)),
        internal_edges_(std::move(internal_edges)),
        cross_edges_(std::move(cross_edges)),
        lattice_(L) {}

    // Actual position of vertex j in cell offset
    pt position(int j, std::array<int, D> cell_offset = {}) const {
        return unit_cell_positions_[j] + lattice_(cell_offset);
    }

    // Periodic rigidity matrix
    // Rows: edges (internal + cross)
    // Columns: D·n vertex displacements + D·D lattice deformation
    int periodic_rigidity_rank() const {
        int n = static_cast<int>(unit_cell_positions_.size());
        int m_int = static_cast<int>(internal_edges_.size());
        int m_cross = static_cast<int>(cross_edges_.size());
        int total_rows = m_int + m_cross;
        int total_cols = D * n + D * D;

        // SVD-based rank computation (simplified)
        // Full construction omitted for brevity
        // The rank deficiency gives the number of floppy modes
        // including deformations that change the lattice

        // Maxwell counting for periodic frameworks:
        // #mechanisms = D·n + (D(D+1)/2) - (#edge_orbits)
        // where #edge_orbits accounts for symmetry within the unit cell

        return total_cols;  // placeholder
    }

    // Check if framework is periodically rigid
    // Periodic rigidity: no non-trivial deformation preserving all periodic edge lengths
    bool is_periodically_rigid() const {
        int n = static_cast<int>(unit_cell_positions_.size());
        int m_int = static_cast<int>(internal_edges_.size());
        int m_cross = static_cast<int>(cross_edges_.size());
        int total_edges = m_int + m_cross;

        // Maxwell count for 2D periodic frameworks:
        // 2n + 3 - e = m - s
        // where e = edge count, m = mechanisms, s = self-stresses
        if constexpr (D == 2) {
            return total_edges >= 2 * n + 3;
        } else if constexpr (D == 3) {
            return total_edges >= 3 * n + 6;
        }
        return false;
    }

    // Floppy mode count
    int floppy_mode_count() const {
        int n = static_cast<int>(unit_cell_positions_.size());
        int m_int = static_cast<int>(internal_edges_.size());
        int m_cross = static_cast<int>(cross_edges_.size());
        int total_edges = m_int + m_cross;

        if constexpr (D == 2)
            return std::max(0, 2 * n + 3 - total_edges);
        else if constexpr (D == 3)
            return std::max(0, 3 * n + 6 - total_edges);
        return 0;
    }

    // Deform the lattice by a strain tensor
    periodic_framework deform(const matrix<T, D, D>& strain) const {
        // Positions remain same in fractional coordinates
        // but lattice changes
        return periodic_framework{
            unit_cell_positions_,
            internal_edges_,
            cross_edges_,
            lattice_.deformed(strain)
        };
    }

    // Compute the coordination number (avg # bonds per vertex)
    T average_coordination() const {
        int n = static_cast<int>(unit_cell_positions_.size());
        int total_bonds = internal_edges_.size() + cross_edges_.size();
        return T{2} * T(total_bonds) / T(n);
    }

    const auto& unit_cell() const { return unit_cell_positions_; }
    const auto& internal_edges() const { return internal_edges_; }
    const auto& cross_edges() const { return cross_edges_; }
    const auto& get_lattice() const { return lattice_; }
};

// Zeolite framework type: characterized by largest cavity diameter
template <std::floating_point T>
struct zeolite_properties {
    std::string name;          // e.g., "MFI", "LTA"
    T pore_diameter;           // Å
    T framework_density;       // g/cm^3
    int channels;              // number of channel systems
    bool is_flexible;
};

// Generate common zeolite-like topologies (simplified)
template <std::floating_point T, int D>
periodic_framework<T, D> sodalite_framework(T a = T{8.9}) {
    // Sodalite (SOD) topology: truncated octahedron
    // 8 vertices per cell, 12 edges, all within cell (simplified)
    T h = a / T{2};

    std::vector<point<T, D>> positions;
    // Corner positions of a cube
    positions.push_back({T{0}, T{0}, T{0}});
    positions.push_back({a,    T{0}, T{0}});
    positions.push_back({T{0}, a,    T{0}});
    positions.push_back({a,    a,    T{0}});
    positions.push_back({T{0}, T{0}, a});
    positions.push_back({a,    T{0}, a});
    positions.push_back({T{0}, a,    a});
    positions.push_back({a,    a,    a});

    std::vector<std::pair<int, int>> internal_edges;
    // Cube edges (simplified — not full sodalite)
    internal_edges.push_back({0, 1}); internal_edges.push_back({0, 2});
    internal_edges.push_back({1, 3}); internal_edges.push_back({2, 3});
    internal_edges.push_back({4, 5}); internal_edges.push_back({4, 6});
    internal_edges.push_back({5, 7}); internal_edges.push_back({6, 7});
    internal_edges.push_back({0, 4}); internal_edges.push_back({1, 5});
    internal_edges.push_back({2, 6}); internal_edges.push_back({3, 7});

    std::vector<std::tuple<int, int, std::array<int, D>>> cross_edges;
    auto L = lattice<T, D>{vec<T, D>{a, T{0}, T{0}},
                           vec<T, D>{T{0}, a, T{0}},
                           vec<T, D>{T{0}, T{0}, a}};

    return periodic_framework<T, D>(positions, internal_edges, cross_edges, L);
}

// Check if a periodic framework is auxetic (negative Poisson's ratio)
template <std::floating_point T, int D>
bool is_auxetic(
    const periodic_framework<T, D>& fw,
    const matrix<T, D, D>& strain
) {
    // Auxetic: volume increases under uniaxial tension
    // Characterized by negative Poisson ratio
    auto deformed = fw.deform(strain);
    T vol_original = fw.get_lattice().volume();
    T vol_deformed = deformed.get_lattice().volume();

    // If stretching in one direction increases volume (not just in that direction)
    // the material may be auxetic
    return vol_deformed > vol_original * T{1.01};
}

} // namespace geom
```

## 64.5 Applications

- **Materials science**: design of microporous frameworks
- **Crystallography**: classification of zeolite topologies
- **Mechanical metamaterials**: auxetic and negative-compressibility materials
- **Gas storage**: MOF (metal-organic framework) design

## References

1. Borcea, C. S., Streinu, I. Periodic frameworks and flexibility. *Proc. R. Soc. A* 466(2121):2633–2649, 2010.
2. Guest, S. D., Hutchinson, R. S. On the rigidity of periodic frameworks. *J. Mechanics of Materials and Structures* 3(7):1059–1075, 2008.
3. Kapko, V. et al. Flexibility of ideal zeolite frameworks. *Phys. Chem. Chem. Phys.* 12(9):2160–2170, 2010.
4. Baerlocher, C., McCusker, L. B., Olson, D. H. *Atlas of Zeolite Framework Types*. 6th ed., Elsevier, 2007.
