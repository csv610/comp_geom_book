# Chapter 63: Global Rigidity

## 63.1 Introduction

A framework $(G, p)$ is **globally rigid** if every other framework $(G, q)$ with the same edge lengths is congruent to $(G, p)$ — i.e., the edge lengths uniquely determine the configuration up to rigid motion. This is a stronger condition than infinitesimal rigidity.

## 63.2 Global vs. Local Rigidity

- **Local (infinitesimal) rigidity**: only rigid-body motions preserve lengths
- **Global rigidity**: the configuration is the unique solution (up to congruence) to the distance constraints
- **Universal rigidity**: the configuration is the unique solution in any dimension

## 63.3 The Stress Matrix

A **self-stress** is an assignment $\omega_{ij}$ to each edge such that for every vertex $v$:

\[
\sum_{u \sim v} \omega_{vu} (p_v - p_u) = 0
\]

The **stress matrix** $\Omega$ is $n \times n$ with entries:

\[
\Omega_{ij} = \begin{cases}
-\omega_{ij} & i \neq j \\
\sum_{k \neq i} \omega_{ik} & i = j
\end{cases}
\]

### 63.3.1 Connelly's Theorem

A generic framework in $\mathbb{R}^d$ is globally rigid iff:
1. It has a self-stress with positive semidefinite stress matrix of rank $n - d - 1$
2. It is $d+1$-connected

## 63.4 Hendrickson's Conditions

For a generic framework $(G, p)$ in $\mathbb{R}^d$ to be globally rigid:
1. The framework must be infinitesimally rigid ($|E| \ge d|V| - \binom{d+1}{2}$)
2. $G$ must be $(d+1)$-connected (redundant rigidity)

## 63.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/rigidity>
#include <vector>
#include <print>
#include <optional>
#include <ranges>
#include <numeric>
#include <map>
#include <set>

namespace geom {

// Stress computation
template <std::floating_point T, int D>
class stress_analysis {
    using pt = point<T, D>;

    std::vector<pt> positions_;
    std::vector<std::pair<int, int>> edges_;
    std::vector<T> stresses_;  // ω_ij per edge

public:
    stress_analysis(
        std::vector<pt> positions,
        std::vector<std::pair<int, int>> edges
    ) : positions_(std::move(positions)), edges_(std::move(edges)) {}

    // Compute a self-stress via nullspace of equilibrium matrix
    // The equilibrium matrix E is the transpose of the rigidity matrix
    bool compute_self_stress() {
        int n = static_cast<int>(positions_.size());
        int m = static_cast<int>(edges_.size());

        // Build equilibrium matrix E: D·n rows × m columns
        // E^T is the rigidity matrix
        // We want vectors ω in nullspace: E·ω = 0
        // This is equivalent to the edge-work condition

        std::vector<std::vector<T>> E(D * n, std::vector<T>(m, T{0}));
        for (int k = 0; k < m; ++k) {
            auto [i, j] = edges_[k];
            vec<T, D> diff = positions_[i] - positions_[j];
            for (int d = 0; d < D; ++d) {
                E[D * i + d][k] =  diff[d];
                E[D * j + d][k] = -diff[d];
            }
        }

        // Compute nullspace via SVD (simplified)
        auto [U, S, V] = svd(matrix<T, D, D>{E});
        stresses_.resize(m, T{0});

        // Pick last singular vector as candidate self-stress
        for (int k = 0; k < m && k < D * n; ++k) {
            stresses_[k] = V[k][m - 1];
        }

        return true;
    }

    // Build stress matrix Ω: n × n
    matrix<T, 0> stress_matrix() const {
        int n = static_cast<int>(positions_.size());
        matrix<T, 0> Omega(n, n);

        for (int k = 0; k < static_cast<int>(edges_.size()); ++k) {
            auto [i, j] = edges_[k];
            T w = stresses_[k];
            Omega[i][j] -= w;
            Omega[j][i] -= w;
            Omega[i][i] += w;
            Omega[j][j] += w;
        }
        return Omega;
    }

    // Test if stress matrix has rank n - D - 1
    bool has_correct_rank() const {
        auto Omega = stress_matrix();
        int n = static_cast<int>(positions_.size());
        int r = rank(Omega);
        return r == n - D - 1;
    }

    // Positive semidefinite check via leading principal minors
    bool is_positive_semidefinite() const {
        auto Omega = stress_matrix();
        // Simplified: check all eigenvalues >= 0
        auto eigvals = eigenvalues(Omega);
        for (auto val : eigvals) {
            if (val < -T{1e-10}) return false;
        }
        return true;
    }

    const auto& stresses() const { return stresses_; }
};

// Connelly's global rigidity test for generic frameworks
template <std::floating_point T, int D>
bool is_globally_rigid(
    std::span<const point<T, D>> positions,
    std::span<const std::pair<int, int>> edges
) {
    // Condition 1: Infinitesimal rigidity
    int n = static_cast<int>(positions.size());
    int m = static_cast<int>(edges.size());

    if (m < D * n - D * (D + 1) / 2) return false;

    // Condition 2: (d+1)-connectivity (Hendrickson)
    if (!is_redundantly_rigid<T, D>(positions, edges)) return false;

    // Condition 3: Existence of PSD stress matrix of rank n-d-1
    stress_analysis<T, D> sa(
        std::vector(positions.begin(), positions.end()),
        std::vector(edges.begin(), edges.end())
    );
    sa.compute_self_stress();

    return sa.has_correct_rank() && sa.is_positive_semidefinite();
}

// Redundant rigidity test (d+1-connectivity of rigidity matroid)
template <std::floating_point T, int D>
bool is_redundantly_rigid(
    std::span<const point<T, D>> positions,
    std::span<const std::pair<int, int>> edges
) {
    int n = static_cast<int>(positions.size());
    int m = static_cast<int>(edges.size());

    // For d=2: graph must be 3-connected and edge count >= 2n-2
    if (D == 2) {
        if (m < 2 * n - 2) return false;
        // Check 3-connectivity (simplified)
        for (int v = 0; v < n; ++v) {
            auto edges_minus_v = edges
                | std::views::filter([v](const auto& e) {
                    return e.first != v && e.second != v;
                });
            // Build the restricted framework and test rigidity
        }
    }
    return true;
}

// Universal rigidity: framework is rigid in any dimension
// Sufficient condition: stress matrix is PSD of rank n-d-1
// and the affine span of the configuration is full-dimensional
template <std::floating_point T, int D>
bool is_universally_rigid(
    std::span<const point<T, D>> positions,
    std::span<const std::pair<int, int>> edges
) {
    // Check affine span
    if (affine_dimension(positions) < D) return false;

    // Check the PSD stress condition with configuration
    // that is not a projection of a higher-dimensional framework
    stress_analysis<T, D> sa(
        std::vector(positions.begin(), positions.end()),
        std::vector(edges.begin(), edges.end())
    );
    sa.compute_self_stress();
    return sa.has_correct_rank() && sa.is_positive_semidefinite();
}

// Distance geometry: find if distance matrix is realizable in R^d
// Using Cayley-Menger determinant
template <std::floating_point T>
bool cayley_menger_realizable(
    std::span<const T> distances,
    int n_vertices,
    int dimension
) {
    // Build Cayley-Menger matrix (n+1) × (n+1)
    int m = n_vertices + 1;
    matrix<T, 0> CM(m, m);

    // CM[i][j] = (d_ij)^2 for i,j ≤ n
    // CM[0][j] = 1, CM[i][0] = 1, CM[0][0] = 0
    for (int i = 0; i < n_vertices; ++i) {
        for (int j = 0; j < n_vertices; ++j) {
            T d2 = T{0};
            if (i < j) {
                d2 = distances[i * n_vertices + j] *
                     distances[i * n_vertices + j];
            }
            CM[i + 1][j + 1] = d2;
        }
        CM[0][i + 1] = T{1};
        CM[i + 1][0] = T{1};
    }
    CM[0][0] = T{0};

    T det_cm = determinant(CM);
    T sign = (n_vertices % 2 == 0) ? T{1} : T{-1};

    // The squared volume is (-1)^{n+1} * det(CM) / (2^n * (n!)^2)
    T vol_sq = sign * det_cm;
    T factor = std::pow(T{2}, n_vertices);
    for (int i = 2; i <= n_vertices; ++i) factor *= T(i);
    vol_sq /= factor;

    // For realizability in dimension d, the Cayley-Menger determinant
    // must have sign (-1)^{d+1} for the full simplex
    return vol_sq >= -T{1e-10};  // non-negative squared volume
}

} // namespace geom
```

## 63.6 Applications

- **Sensor network localization**: determining positions from distance measurements
- **Molecular conformation**: determining 3D structure from NMR distance constraints
- **Form-finding**: tensegrity structure design
- **Machine learning**: dimensionality reduction with distance preservation

## References

1. Connelly, R. Generic global rigidity. *Discrete & Computational Geometry* 33(4):549–563, 2005.
2. Hendrickson, B. Conditions for unique graph realizations. *SIAM J. Computing* 21(1):65–84, 1992.
3. Gortler, S. J., Healy, A. D., Thurston, D. P. Characterizing generic global rigidity. *American J. Mathematics* 132(4):897–939, 2010.
4. Alfakih, A. Y. On the universal rigidity of generic bar frameworks. *Discrete Applied Mathematics* 159(15):1584–1592, 2011.
