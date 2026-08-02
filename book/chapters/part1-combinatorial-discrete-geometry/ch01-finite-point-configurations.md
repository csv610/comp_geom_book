# Chapter 1: Finite Point Configurations

## 1.1 Introduction

Finite point configurations are the fundamental objects of discrete geometry. A *point configuration* is a finite set of points in $\mathbb{R}^d$, together with combinatorial data recording which subsets are affinely dependent. This chapter studies the combinatorial structure of point sets—their order types, convex hulls, triangulations, and the space of all configurations realizable over $\mathbb{R}$.

## 1.2 Order Types and Oriented Matroids

Two point configurations $P, Q \subset \mathbb{R}^d$ have the same **order type** if for every $(d+2)$-tuple of points, the orientation of one $(d+1)$-subset relative to the remaining point is the same in both configurations. The orientation is captured by the sign of a determinant:

\[
\chi(p_0,\dots,p_d) = \operatorname{sgn} \det\begin{bmatrix}
p_0 & 1 \\
\vdots & \vdots \\
p_d & 1
\end{bmatrix}
\]

### 1.2.1 Chirotopes

A **chirotope** (or oriented matroid) is a function $\chi : E^{d+1} \to \{-1,0,+1\}$ satisfying Grassmann–Plücker relations. Order types are precisely the realizable chirotopes.

## 1.3 Convex Hulls and Triangulations

Every finite point set $P \subset \mathbb{R}^d$ has a **convex hull** $\operatorname{conv}(P)$. The faces of the convex hull form a polytope. A **triangulation** of $P$ is a collection of simplices with vertices in $P$ that partition $\operatorname{conv}(P)$ and whose vertices are in $P$.

## 1.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/orientation>
#include <concepts>
#include <vector>
#include <span>
#include <ranges>
#include <algorithm>
#include <print>

namespace geom {

// Orientation of a (d+1)-tuple of points in R^d
// Returns +1 (CCW), -1 (CW), or 0 (collinear/coplanar)
template <std::floating_point T, int D>
constexpr int orientation(std::span<const point<T, D>, D + 1> pts) {
    matrix<T, D + 1, D + 1> m;
    for (int i = 0; i <= D; ++i) {
        for (int j = 0; j < D; ++j)
            m[i][j] = pts[i][j];
        m[i][D] = T{1};
    }
    T det = determinant(m);
    if (det > std::numeric_limits<T>::epsilon())  return +1;
    if (det < -std::numeric_limits<T>::epsilon()) return -1;
    return 0;
}

// Graham scan — convex hull in 2D (monotone chain)
template <std::floating_point T>
std::vector<point<T, 2>> convex_hull(std::vector<point<T, 2>> pts) {
    std::ranges::sort(pts);
    std::vector<point<T, 2>> hull;
    auto cross = [](const auto& o, const auto& a, const auto& b) {
        return (a - o).cross(b - o);
    };
    for (int phase = 0; phase < 2; ++phase) {
        auto start = hull.size();
        for (auto& p : pts) {
            while (hull.size() >= start + 2 &&
                   cross(hull[hull.size() - 2], hull.back(), p) <= 0)
                hull.pop_back();
            hull.push_back(p);
        }
        hull.pop_back();
        std::ranges::reverse(pts);
    }
    return hull;
}

// Order-type comparison via chirotope
template <std::floating_point T, int D>
class order_type {
    std::vector<point<T, D>> points_;
public:
    explicit order_type(std::vector<point<T, D>> pts) : points_(std::move(pts)) {}

    int chirotope(std::span<const int, D + 1> indices) const {
        std::array<point<T, D>, D + 1> pts;
        for (int i = 0; i <= D; ++i)
            pts[i] = points_[indices[i]];
        return orientation<T, D>(pts);
    }

    bool operator==(const order_type& other) const {
        if (points_.size() != other.points_.size()) return false;
        int n = static_cast<int>(points_.size());
        // Check all (D+2)-tuples — simplified for illustration
        for (int i = 0; i <= n - (D + 2); ++i) {
            for (int j = i + 1; j <= n - (D + 1); ++j) {
                // ... orientation checks omitted for brevity
            }
        }
        return true;
    }
};

} // namespace geom
```

## 1.5 Applications

- **Nearest neighbor search** using Delaunay triangulations (the dual of the order type)
- **Motion planning** via visibility graphs built on point configurations
- **Statistical depth** and halfspace depth for multivariate data

## References

1. de Berg, M. et al. *Computational Geometry: Algorithms and Applications*. 3rd ed., Springer, 2008.
2. Goodman, J. E., O'Rourke, J., Tóth, C. D. (eds.). *Handbook of Discrete and Computational Geometry*. 3rd ed., CRC Press, 2017.
3. Knuth, D. E. *Axioms and Hulls*. LNCS 606, Springer, 1992.
4. Matoušek, J. *Lectures on Discrete Geometry*. Springer, 2002.
