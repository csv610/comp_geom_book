# Chapter 65: Structural and Molecular Biology

## 65.1 Introduction

Geometric methods are fundamental in structural biology for modeling macromolecular conformations, protein folding, ligand docking, and molecular interactions. Computational geometry provides algorithms for contact analysis, cavity detection, and structural alignment.

## 65.2 Protein Structure

Proteins are chains of amino acids folded into specific 3D structures. The geometry of a protein is described by:
- **Backbone atoms**: N, C$_\alpha$, C, O
- **Dihedral angles**: $\phi$ (phi), $\psi$ (psi), $\omega$ (omega)
- **Ramachandran plot**: allowed $(\phi, \psi)$ regions

### 65.2.1 Voronoi Diagrams of Atoms

The **Voronoi diagram** of atoms (weighted by van der Waals radii) decomposes space into regions closer to one atom than any other. The **Alpha shape** (or union of balls) describes the molecular surface.

## 65.3 Molecular Docking

Molecular docking predicts the binding orientation of a ligand (small molecule) to a protein receptor. The problem is to maximize shape complementarity and chemical matching while minimizing energy.

## 65.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/vector>
#include <geom/matrix>
#include <geom/quaternion>
#include <geom/voronoi>
#include <vector>
#include <array>
#include <print>
#include <optional>
#include <ranges>
#include <cmath>
#include <random>
#include <numbers>

namespace geom {

// Atom representation
template <std::floating_point T>
struct atom {
    point<T, 3> position;
    T           van_der_waals_radius;  // Å
    int         atomic_number;
    std::string element;

    auto operator<=>(const atom&) const = default;
};

// Residue (amino acid)
template <std::floating_point T>
struct residue {
    std::string name;  // e.g., "ALA", "GLY"
    std::vector<atom<T>> atoms;
    int residue_index;
};

// Protein chain
template <std::flexing_point T>
class protein {
    std::vector<residue<T>> residues_;

public:
    explicit protein(std::vector<residue<T>> residues)
        : residues_(std::move(residues)) {}

    // Compute backbone dihedral angles (phi, psi)
    struct dihedral_angles {
        std::optional<T> phi;  // C_{i-1} - N_i - Cα_i - C_i
        std::optional<T> psi;  // N_i - Cα_i - C_i - N_{i+1}
    };

    dihedral_angles compute_angles(int residue_index) const {
        dihedral_angles result;
        int n = static_cast<int>(residues_.size());
        if (residue_index <= 0 || residue_index >= n) return result;

        // Need atoms from residues i-1, i, i+1
        // Extract backbone atoms (simplified naming)
        auto& prev = residues_[residue_index - 1];
        auto& curr = residues_[residue_index];
        auto& next = residues_[residue_index + 1];

        // Find Cα, C, N atoms (simplified — real code needs atom name lookup)
        // phi: C(i-1) - N(i) - Ca(i) - C(i)
        // psi: N(i) - Ca(i) - C(i) - N(i+1)

        return result;
    }
};

// Ramachandran plot: allowed (phi, psi) regions
template <std::floating_point T>
class ramachandran_plot {
    // Simplified allowed regions for general amino acids
    // (excluding glycine and proline)
    struct region {
        T min_phi, max_phi;
        T min_psi, max_psi;
    };

    std::vector<region> allowed_regions_;

public:
    ramachandran_plot() {
        // Right-handed alpha helix
        allowed_regions_.push_back({-T{90}, -T{40}, -T{60}, -T{40}});
        // Beta sheet
        allowed_regions_.push_back({-T{150}, -T{100}, T{100}, T{160}});
        // Left-handed alpha helix
        allowed_regions_.push_back({T{40}, T{90}, T{30}, T{60}});
    }

    bool is_allowed(T phi, T psi) const {
        phi = phi * T{180} / std::numbers::pi_v<T>;
        psi = psi * T{180} / std::numbers::pi_v<T>;
        for (const auto& r : allowed_regions_) {
            if (phi >= r.min_phi && phi <= r.max_phi &&
                psi >= r.min_psi && psi <= r.max_psi)
                return true;
        }
        return false;
    }
};

// RMSD (Root Mean Square Deviation) for structural alignment
template <std::floating_point T>
T rmsd(
    std::span<const point<T, 3>> coords1,
    std::span<const point<T, 3>> coords2
) {
    int n = static_cast<int>(coords1.size());
    if (n == 0) return T{0};
    if (static_cast<int>(coords2.size()) != n) {
        throw std::invalid_argument("Coordinate count mismatch");
    }

    T sum_sq = T{0};
    for (int i = 0; i < n; ++i) {
        sum_sq += distance_squared(coords1[i], coords2[i]);
    }
    return std::sqrt(sum_sq / T(n));
}

// Kabsch algorithm: optimal rotation for structural alignment
template <std::floating_point T>
struct alignment_result {
    matrix<T, 3, 3> rotation;
    vec<T, 3>       translation;
    T               rmsd;
};

template <std::floating_point T>
alignment_result<T> kabsch_align(
    std::span<const point<T, 3>> reference,
    std::span<const point<T, 3>> mobile
) {
    int n = static_cast<int>(reference.size());
    if (n == 0) return {};

    // Compute centroids
    vec<T, 3> cent_ref{}, cent_mob{};
    for (int i = 0; i < n; ++i) {
        cent_ref += reference[i];
        cent_mob += mobile[i];
    }
    cent_ref /= T(n);
    cent_mob /= T(n);

    // Cross-covariance matrix
    matrix<T, 3, 3> H{};
    for (int i = 0; i < n; ++i) {
        auto r = reference[i] - cent_ref;
        auto m = mobile[i] - cent_mob;
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                H[j][k] += r[j] * m[k];
    }

    // SVD: H = U Σ V^T
    auto [U, S, V] = svd(H);

    // Optimal rotation: R = V U^T
    auto R = V * transpose(U);

    // Ensure right-handed coordinate system
    if (determinant(R) < T{0}) {
        V[2][0] = -V[2][0];
        V[2][1] = -V[2][1];
        V[2][2] = -V[2][2];
        R = V * transpose(U);
    }

    // Translation
    vec<T, 3> t = cent_ref - R * cent_mob;

    // Compute aligned coordinates and RMSD
    std::vector<point<T, 3>> aligned(n);
    for (int i = 0; i < n; ++i) {
        aligned[i] = R * mobile[i] + t;
    }

    return {.rotation = R, .translation = t, .rmsd = rmsd(reference, aligned)};
}

// Molecular surface via alpha shapes (simplified)
template <std::floating_point T>
class molecular_surface {
    struct weighted_point {
        point<T, 3> center;
        T           radius;
    };

    std::vector<weighted_point> atoms_;

public:
    explicit molecular_surface(std::span<const atom<T>> atoms) {
        for (const auto& a : atoms) {
            atoms_.push_back({a.position, a.van_der_waals_radius});
        }
    }

    // Solvent accessible surface area (SASA) via rolling ball method
    // Uses the Shrake–Rupley algorithm
    T compute_sasa(T probe_radius = T{1.4}) const {
        int n = static_cast<int>(atoms_.size());
        T total_area = T{0};

        for (int i = 0; i < n; ++i) {
            // Sample points on expanded sphere
            constexpr int N_SAMPLES = 92;  // icosahedral subdivision
            std::vector<point<T, 3>> sample_pts;

            // Generate approximately uniform points on sphere via
            // golden spiral method
            for (int k = 0; k < N_SAMPLES; ++k) {
                T theta = std::acos(T{1} - T{2} * T(k) / T(N_SAMPLES));
                T phi = std::numbers::pi_v<T> * (T{1} + std::sqrt(T{5})) * T(k);
                T r = atoms_[i].radius + probe_radius;
                sample_pts.push_back(atoms_[i].center + vec<T,3>{
                    r * std::sin(theta) * std::cos(phi),
                    r * std::sin(theta) * std::sin(phi),
                    r * std::cos(theta)
                });
            }

            // Count points accessible to probe
            int accessible = 0;
            for (const auto& pt : sample_pts) {
                bool buried = false;
                for (int j = 0; j < n; ++j) {
                    if (i == j) continue;
                    T d = distance(pt, atoms_[j].center);
                    if (d < atoms_[j].radius + probe_radius - T{0.1}) {
                        buried = true;
                        break;
                    }
                }
                if (!buried) ++accessible;
            }

            T area_fraction = T(accessible) / T(N_SAMPLES);
            T sphere_area = T{4} * std::numbers::pi_v<T> *
                (atoms_[i].radius + probe_radius) * (atoms_[i].radius + probe_radius);
            total_area += area_fraction * sphere_area;
        }

        return total_area;
    }

    // Detect cavities (buried voids)
    std::vector<T> cavity_volumes() const {
        // Simplified: discretize bounding box and find
        // grid points inaccessible to probe but accessible to solvent
        std::vector<T> volumes;
        // ...
        return volumes;
    }
};

// Ligand docking: shape complementarity score (simplified)
template <std::floating_point T>
T shape_complementarity(
    std::span<const atom<T>> receptor,
    std::span<const atom<T>> ligand,
    const matrix<T, 3, 3>& rotation,
    const vec<T, 3>& translation
) {
    T score = T{0};

    // Transform ligand atoms
    for (const auto& la : ligand) {
        point<T, 3> lp = rotation * la.position + translation;

        // Find distance to nearest receptor atom
        T min_d = std::numeric_limits<T>::max();
        for (const auto& ra : receptor) {
            T d = distance(lp, ra.position);
            min_d = std::min(min_d, d);
        }

        // Lennard-Jones-like potential
        T r_vdw = la.van_der_waals_radius;
        T ratio = min_d / r_vdw;
        if (ratio < T{0.8}) {
            score -= T{10};  // severe clash
        } else if (ratio < T{1.0}) {
            score -= T{5} * (T{1} - ratio) / T{0.2};  // mild clash
        } else if (ratio < T{1.2}) {
            score += T{1};  // good contact
        }
    }

    return score;
}

} // namespace geom
```

## 65.5 Applications

- **Drug discovery**: virtual screening of ligands
- **Protein design**: computational enzyme design
- **Cryo-EM**: 3D reconstruction from electron microscopy
- **MD simulation**: analysis of molecular dynamics trajectories

## References

1. Ramachandran, G. N., Ramakrishnan, C., Sasisekharan, V. Stereochemistry of polypeptide chain configurations. *J. Molecular Biology* 7:95–99, 1963.
2. Kabsch, W. A solution for the best rotation to relate two sets of vectors. *Acta Crystallographica A* 32:922–923, 1976.
3. Connolly, M. L. Solvent-accessible surfaces of proteins and nucleic acids. *Science* 221(4612):709–713, 1983.
4. Edelsbrunner, H., Mücke, E. P. Three-dimensional alpha shapes. *ACM Trans. Graphics* 13(1):43–72, 1994.
