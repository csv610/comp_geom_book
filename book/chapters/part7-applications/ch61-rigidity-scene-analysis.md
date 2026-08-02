# Chapter 61: Rigidity and Scene Analysis

## 61.1 Introduction

Rigidity theory studies when a structure (framework) of bars and joints is rigid — i.e., when the only continuous motions preserving all bar lengths are rigid-body motions. Scene analysis asks when a set of points and lines in multiple images determines a unique 3D configuration.

## 61.2 Bar-Joint Frameworks

A **bar-joint framework** $(G, p)$ consists of a graph $G = (V, E)$ with vertices embedded at positions $p : V \to \mathbb{R}^d$. The **rigidity matrix** $R(p)$ has one row per edge $(i,j)$:

\[
\begin{bmatrix} \cdots & (p_i - p_j)^T & \cdots & (p_j - p_i)^T & \cdots \end{bmatrix}
\]

### 61.2.1 Infinitesimal Rigidity

A framework is **infinitesimally rigid** if the only solutions to $R(p) \cdot v = 0$ are trivial (translations and rotations). For $d=2$, this is equivalent to the rank condition:

\[
\text{rank } R(p) = 2|V| - 3
\]

### 61.2.2 Laman's Theorem

A generic framework in $\mathbb{R}^2$ is minimally rigid iff $|E| = 2|V| - 3$ and every subset $V' \subseteq V$ with $|V'| \ge 2$ spans at most $2|V'| - 3$ edges.

## 61.3 Scene Analysis from Multiple Views

Given $m$ perspective views of a set of 3D points, the **structure-from-motion** problem recovers both camera poses and 3D structure. The fundamental matrix $F$ relates corresponding points:

\[
\mathbf{x}'^T F \mathbf{x} = 0
\]

## 61.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/vector>
#include <geom/graph>
#include <vector>
#include <array>
#include <print>
#include <optional>
#include <ranges>
#include <numeric>
#include <cmath>

namespace geom {

// Rigidity matrix construction
template <std::floating_point T, int D>
class rigidity_matrix {
    using pt = point<T, D>;

public:
    static matrix<T, D, D> build_row(const pt& pi, const pt& pj) {
        matrix<T, D, D> row{};  // will be placed in full matrix
        // Each row has (p_i - p_j)^T in the i-th block,
        // and (p_j - p_i)^T in the j-th block
        // We store the per-edge contribution
        return row;
    }

    // Full rigidity matrix: |E| rows × D|V| columns
    static matrix<T, D, D> build(
        std::span<const pt> positions,
        std::span<const std::pair<int, int>> edges
    ) {
        int n = static_cast<int>(positions.size());
        int m = static_cast<int>(edges.size());

        // R is m × (D*n)
        // For efficient storage, construct edge list
        std::vector<std::vector<T>> R(m, std::vector<T>(D * n, T{0}));

        for (int k = 0; k < m; ++k) {
            auto [i, j] = edges[k];
            vec<T, D> diff = positions[i] - positions[j];
            for (int d = 0; d < D; ++d) {
                R[k][D * i + d] =  diff[d];
                R[k][D * j + d] = -diff[d];
            }
        }

        return matrix<T, D, D>{R};  // simplified wrap
    }

    // Test infinitesimal rigidity via rank
    static bool is_infinitesimally_rigid(
        std::span<const pt> positions,
        std::span<const std::pair<int, int>> edges
    ) {
        int n = static_cast<int>(positions.size());
        int m = static_cast<int>(edges.size());
        if (m < D * n - D * (D + 1) / 2) return false;

        auto R = build(positions, edges);
        int r = rank(R);
        int expected = D * n - D * (D + 1) / 2;
        return r >= expected;
    }
};

// Laman's condition for 2D
template <std::floating_point T>
bool laman_condition(
    int n,
    std::span<const std::pair<int, int>> edges
) {
    int m = static_cast<int>(edges.size());
    if (m != 2 * n - 3) return false;

    // Check every proper subset V' with |V'| >= 2
    // spans at most 2|V'| - 3 edges
    for (int mask = 3; mask < (1 << n); ++mask) {
        if ((mask & (mask - 1)) == 0) continue;  // skip 0 and single bits
        int count = std::popcount(static_cast<unsigned>(mask));
        if (count < 2) continue;

        // Count edges within subset
        int edge_count = 0;
        for (const auto& [i, j] : edges) {
            if ((mask & (1 << i)) && (mask & (1 << j))) {
                ++edge_count;
            }
        }

        if (edge_count > 2 * count - 3) return false;
    }
    return true;
}

// Structure from motion: 8-point algorithm for fundamental matrix
template <std::floating_point T>
class fundamental_matrix {
    std::array<T, 9> data_{};

public:
    // Compute F from 8+ point correspondences
    static fundamental_matrix from_correspondences(
        std::span<const point<T, 2>> pts1,
        std::span<const point<T, 2>> pts2
    ) {
        int n = static_cast<int>(pts1.size());
        if (n < 8) return {};

        // Build the 8-point design matrix A (n × 9)
        // Each row: [x'x, x'y, x', y'x, y'y, y', x, y, 1]
        matrix<T, 9, 9> A{};  // stored as 9×9 for SVD

        for (int i = 0; i < n; ++i) {
            T x  = pts1[i].x(), y  = pts1[i].y();
            T xp = pts2[i].x(), yp = pts2[i].y();
            int r = i % 9;
            A[r][0] = xp * x; A[r][1] = xp * y; A[r][2] = xp;
            A[r][3] = yp * x; A[r][4] = yp * y; A[r][5] = yp;
            A[r][6] = x;      A[r][7] = y;      A[r][8] = 1;
        }

        // F is the last column of V in the SVD decomposition
        auto [U, S, V] = svd(A);
        fundamental_matrix F;
        for (int i = 0; i < 9; ++i)
            F.data_[i] = V[i][8];

        // Enforce rank-2 constraint: set smallest singular value to 0
        auto [Uf, Sf, Vf] = svd(matrix<T, 3, 3>{F.data_});
        Sf[2][2] = T{0};
        auto F_rank2 = Uf * Sf * transpose(Vf);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                F.data_[i * 3 + j] = F_rank2[i][j];

        return F;
    }

    // Epipolar line for a point in first image
    line<T, 2> epipolar_line(const point<T, 2>& pt) const {
        // l' = F * [x, y, 1]^T
        T a = data_[0] * pt.x() + data_[1] * pt.y() + data_[2];
        T b = data_[3] * pt.x() + data_[4] * pt.y() + data_[5];
        T c = data_[6] * pt.x() + data_[7] * pt.y() + data_[8];
        return line<T, 2>{a, b, c};
    }

    // Sampson distance: first-order geometric error
    T sampson_distance(const point<T, 2>& pt1, const point<T, 2>& pt2) const {
        // F * [x,y,1]
        T a1 = data_[0]*pt1.x() + data_[1]*pt1.y() + data_[2];
        T b1 = data_[3]*pt1.x() + data_[4]*pt1.y() + data_[5];
        T c1 = data_[6]*pt1.x() + data_[7]*pt1.y() + data_[8];

        // F^T * [x',y',1]
        T a2 = data_[0]*pt2.x() + data_[3]*pt2.y() + data_[6];
        T b2 = data_[1]*pt2.x() + data_[4]*pt2.y() + data_[7];

        T res = a1*pt2.x() + b1*pt2.y() + c1;
        return res*res / (a1*a1 + b1*b1 + a2*a2 + b2*b2);
    }
};

// Triangulation of a 3D point from two views
template <std::floating_point T>
std::optional<point<T, 3>> triangulate(
    const point<T, 2>& pt1, const matrix<T, 3, 4>& P1,
    const point<T, 2>& pt2, const matrix<T, 3, 4>& P2
) {
    // Build 4×4 system: A * X = 0
    // Using the DLT method
    matrix<T, 4, 4> A{};
    for (int i = 0; i < 4; ++i) {
        A[0][i] = pt1.x() * P1[2][i] - P1[0][i];
        A[1][i] = pt1.y() * P1[2][i] - P1[1][i];
        A[2][i] = pt2.x() * P2[2][i] - P2[0][i];
        A[3][i] = pt2.y() * P2[2][i] - P2[1][i];
    }

    auto [U, S, V] = svd(A);
    // X is last column of V
    T w = V[3][3];
    if (std::abs(w) < T{1e-15}) return std::nullopt;
    return point<T, 3>{V[0][3] / w, V[1][3] / w, V[2][3] / w};
}

} // namespace geom
```

## 61.5 Applications

- **Structural engineering**: analysis of truss and tensegrity structures
- **Computer vision**: 3D reconstruction from photographs
- **Protein structure**: rigidity analysis of molecular conformations
- **Robotics**: parallel platform kinematics (Stewart platform)

## References

1. Laman, G. On graphs and rigidity of plane skeletal structures. *J. Engineering Mathematics* 4:331–340, 1970.
2. Asimow, L., Roth, B. The rigidity of graphs. *Trans. AMS* 245:279–289, 1978.
3. Hartley, R., Zisserman, A. *Multiple View Geometry in Computer Vision*. 2nd ed., Cambridge University Press, 2004.
4. Connelly, R., Whiteley, W. Global rigidity: the effect of coning. *Discrete & Computational Geometry* 43(4):717–741, 2010.
