# Chapter 62: Rigidity of Symmetric Frameworks

## 62.1 Introduction

Many real-world structures exhibit symmetry — molecules, geodesic domes, and deployable structures. **Symmetry-forced rigidity** considers only motions that preserve the framework's symmetry group. This chapter presents group-theoretic methods for analyzing rigidity under symmetry.

## 62.2 Symmetry Groups and Representations

A framework $(G, p)$ has symmetry group $\Gamma$ if there is a group homomorphism $\Gamma \to \text{Aut}(G)$ with a linear representation $\rho : \Gamma \to GL(\mathbb{R}^d)$ such that:

\[
p(\gamma(v)) = \rho(\gamma) p(v), \quad \forall \gamma \in \Gamma, v \in V
\]

### 62.2.1 Irreducible Representations

The key tool is **representation theory**: decompose the rigidity matrix into irreducible representations of $\Gamma$. The symmetry-extended Maxwell counting rule is:

\[
\Gamma_{\text{edge}} - \Gamma_{\text{vertex}} + \Gamma_{\text{trivial}} = \sum_{\mu} m_\mu \Gamma_\mu
\]

where $m_\mu$ counts the number of infinitesimal mechanisms in representation $\mu$.

## 62.3 Symmetry-Forced Rigidity

A framework is **symmetry-forced rigid** if the only symmetry-preserving motions are rigid motions. This is a weaker condition than general rigidity. For example, a rectangle (symmetry $D_2$) is symmetry-forced rigid but not infinitesimally rigid (it has a non-symmetric flex into a parallelogram).

## 62.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/rigidity>
#include <vector>
#include <array>
#include <map>
#include <print>
#include <ranges>
#include <complex>
#include <algorithm>

namespace geom {

// Point group symmetry in 2D: cyclic (Cn) and dihedral (Dn)
enum class point_group_2d {
    C1, C2, C3, C4, C6,
    D1, D2, D3, D4, D6
};

// Representation of group element actions on R^2
template <std::floating_point T>
matrix<T, 2, 2> rotation_matrix(T theta) {
    return {
        {std::cos(theta), -std::sin(theta)},
        {std::sin(theta),  std::cos(theta)}
    };
}

template <std::floating_point T>
matrix<T, 2, 2> reflection_matrix(T angle) {
    // Reflection through line at given angle
    T c = std::cos(T{2} * angle);
    T s = std::sin(T{2} * angle);
    return {{c, s}, {s, -c}};
}

// Symmetry-adapted framework
template <std::floating_point T, int D>
class symmetric_framework {
    using pt = point<T, D>;

    std::vector<pt> positions_;
    std::vector<std::pair<int, int>> edges_;
    point_group_2d group_;
    int order_;  // number of symmetry operations

public:
    symmetric_framework(
        std::vector<pt> positions,
        std::vector<std::pair<int, int>> edges,
        point_group_2d group
    ) : positions_(std::move(positions)),
        edges_(std::move(edges)),
        group_(group) {
        order_ = compute_order(group_);
    }

    static int compute_order(point_group_2d g) {
        switch (g) {
        case point_group_2d::C1: return 1;
        case point_group_2d::C2: return 2;
        case point_group_2d::C3: return 3;
        case point_group_2d::C4: return 4;
        case point_group_2d::C6: return 6;
        case point_group_2d::D1: return 2;
        case point_group_2d::D2: return 4;
        case point_group_2d::D3: return 6;
        case point_group_2d::D4: return 8;
        case point_group_2d::D6: return 12;
        }
        return 1;
    }

    // Generate orbit of a vertex under the symmetry group
    std::vector<pt> orbit(const pt& p, int vertex_idx) const {
        std::vector<pt> result;
        result.push_back(p);

        switch (group_) {
        case point_group_2d::C4: {
            for (int k = 1; k < 4; ++k) {
                T theta = T(k) * std::numbers::pi_v<T> / T{2};
                auto R = rotation_matrix<T>(theta);
                vec<T, D> v = p - center_of_mass(positions_);
                result.push_back(center_of_mass(positions_) + R * v);
            }
            break;
        }
        case point_group_2d::C3: {
            for (int k = 1; k < 3; ++k) {
                T theta = T(k) * T{2} * std::numbers::pi_v<T> / T{3};
                auto R = rotation_matrix<T>(theta);
                vec<T, D> v = p - center_of_mass(positions_);
                result.push_back(center_of_mass(positions_) + R * v);
            }
            break;
        }
        default:
            break;
        }
        return result;
    }

    // Symmetry-forced rigidity test
    // Check if the only symmetry-preserving motions are rigid-body motions
    bool is_symmetry_forced_rigid() const {
        int n = static_cast<int>(positions_.size());
        if (n == 0) return true;

        // Build symmetry-adapted rigidity matrix
        // For each edge (i,j), we have rows for the edge and its
        // symmetric copies

        // Simplified: count linearly independent constraints
        // after symmetrization
        std::vector<vec<T, D>> constraints;
        std::vector<pt> com = {center_of_mass(positions_)};

        for (const auto& [i, j] : edges_) {
            vec<T, D> diff = positions_[i] - positions_[j];
            constraints.push_back(diff);

            // Add symmetry-related constraints
            if (order_ > 1) {
                for (int k = 1; k < order_; ++k) {
                    // Apply the k-th symmetry operation
                    // (simplified: assumes C_n rotation)
                    T theta = T(k) * T{2} * std::numbers::pi_v<T> / T(order_);
                    auto R = rotation_matrix<T>(theta);
                    constraints.push_back(R * diff);
                }
            }
        }

        // Check if symmetric constraints span all (D-1) dimensions
        // after factoring out translations
        auto [U, S, V] = svd(matrix<T, D, D>{constraints});
        int rank = 0;
        for (int i = 0; i < D; ++i) {
            if (S[i][i] > T{1e-10}) ++rank;
        }

        return rank >= D - 1;
    }

    // Orbit matrix (Schulze's approach for symmetry-forced rigidity)
    // The orbit matrix reduces the full rigidity matrix by one orbit per vertex
    matrix<T, D, D> orbit_matrix() const {
        int n = static_cast<int>(positions_.size());
        int m = static_cast<int>(edges_.size());

        // Orbit matrix: one row per edge orbit, D columns per vertex orbit
        // For a framework with N symmetry orbits of vertices:
        int N_orbits = n / order_;
        matrix<T, D, D> M{};  // simplified: should be |edge_orbits| × D·|vertex_orbits|

        // Represent each orbit by its representative vertex
        std::map<int, bool> visited;
        std::vector<int> rep_vertices;

        for (int v = 0; v < n; ++v) {
            if (!visited[v]) {
                rep_vertices.push_back(v);
                auto orb = orbit(positions_[v], v);
                for (size_t k = 0; k < orb.size(); ++k) {
                    // Mark all vertices in this orbit (simplified mapping)
                    if (v + static_cast<int>(k) < n)
                        visited[v + k] = true;
                }
            }
        }

        return M;
    }

    // Center of mass
    pt center_of_mass(std::span<const pt> pts) const {
        pt com{};
        for (const auto& p : pts) com += p;
        return com / static_cast<T>(pts.size());
    }
};

// Symmetry-extended Maxwell rule (Guest & Fowler)
template <std::floating_point T>
struct symmetry_maxwell_counts {
    int n_edges;
    int n_vertices;
    int n_mechanisms;  // number of symmetry-allowed mechanisms
    int n_states_of_self_stress;  // number of independent self-stresses

    void compute(
        const symmetric_framework<T, 2>& fw,
        int dimension
    ) {
        // b - d·v + (d(d+1)/2) = m - s
        // where m = mechanisms, s = states of self-stress
        // Placeholder computation
        n_mechanisms = 0;
        n_states_of_self_stress = 0;
    }
};

// Character table for point group C_{4v} (simplified)
template <std::floating_point T>
struct character_table {
    struct irrep {
        std::string name;
        std::vector<T> characters;
    };
    std::vector<irrep> irreps;
    std::vector<std::string> class_names;

    static character_table for_group(point_group_2d g) {
        character_table ct;
        switch (g) {
        case point_group_2d::C2:
            ct.class_names = {"E", "C2"};
            ct.irreps = {{"A", {1, 1}}, {"B", {1, -1}}};
            break;
        case point_group_2d::C3:
            ct.class_names = {"E", "C3", "C3^2"};
            ct.irreps = {
                {"A", {1, 1, 1}},
                {"E", {1, -0.5 - 0.866i, -0.5 + 0.866i}}
            };
            break;
        case point_group_2d::C4:
            ct.class_names = {"E", "C4", "C2", "C4^3"};
            ct.irreps = {
                {"A", {1, 1, 1, 1}},
                {"B", {1, -1, 1, -1}},
                {"E", {2, 0, -2, 0}}
            };
            break;
        default:
            break;
        }
        return ct;
    }
};

} // namespace geom
```

## 62.5 Applications

- **Molecular chemistry**: predicting vibration modes of symmetric molecules
- **Deployable structures**: analyzing scissor linkages and retractable roofs
- **Architecture**: geodesic domes and tensegrity structures
- **Nanomaterials**: carbon nanotubes and graphene sheets

## References

1. Fowler, P. W., Guest, S. D. A symmetry extension of Maxwell's rule for rigidity of frames. *Int. J. Solids and Structures* 37(12):1793–1804, 2000.
2. Schulze, B., Whiteley, W. The orbit rigidity matrix of a symmetric framework. *Discrete & Computational Geometry* 46(3):561–598, 2011.
3. Connelly, R., Fowler, P. W., Guest, S. D. Symmetry and rigidity: a review. *Phil. Trans. R. Soc. A* 372:20130142, 2014.
4. Kangwai, R. D., Guest, S. D. Symmetry-adapted equilibrium matrices. *Int. J. Solids and Structures* 37(9):1525–1548, 2000.
