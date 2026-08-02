# Chapter 7: Lattice Points and Polytopes

## 7.1 Introduction

A **lattice polytope** is the convex hull of finitely many integer lattice points in $\mathbb{Z}^d$. The study of lattice points inside polytopes connects geometry, number theory, and combinatorics. The central problem is understanding the **Ehrhart polynomial** $L_P(t) = |tP \cap \mathbb{Z}^d|$, which counts lattice points in dilations of $P$.

## 7.2 Ehrhart Theory

**Ehrhart's theorem** states that for a $d$-dimensional lattice polytope $P$, the function $L_P(t)$ is a polynomial of degree $d$ in $t$:

\[
L_P(t) = \operatorname{vol}(P)\, t^d + \frac{\operatorname{vol}(\partial P)}{2}\, t^{d-1} + \dots + \chi(P)
\]

where $\chi(P) = 1$ is the Euler characteristic.

### 7.2.1 Pick's Theorem

In dimension 2, Pick's theorem gives a closed form. For a lattice polygon $P$ with $I$ interior lattice points and $B$ boundary lattice points:

\[
\operatorname{area}(P) = I + \frac{B}{2} - 1
\]

## 7.3 Minkowski's Theorem

**Minkowski's first theorem** states that a centrally symmetric convex body $K$ with $\operatorname{vol}(K) > 2^d$ contains a non-zero integer lattice point. **Minkowski's second theorem** refines this using successive minima.

## 7.4 Barvinok's Algorithm

Barvinok's algorithm computes $L_P(t)$ in polynomial time for fixed dimension via signed decomposition into unimodular cones.

## 7.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polyhedron>
#include <geom/lattice>
#include <concepts>
#include <vector>
#include <map>
#include <ranges>
#include <algorithm>
#include <print>

namespace geom {

// A lattice point in Z^d
template <int D>
using lattice_point = point<int, D>;

// Lattice polytope: convex hull of integer points
template <std::floating_point T, int D>
class lattice_polytope {
    std::vector<lattice_point<D>> generators_;
    polyhedron<T, D> hull_;

public:
    lattice_polytope(std::vector<lattice_point<D>> pts)
        : generators_(std::move(pts))
    {
        std::vector<point<T, D>> fp;
        for (auto& p : generators_)
            fp.emplace_back(static_cast<T>(p[0]),
                           static_cast<T>(p[1]));
        hull_ = polyhedron<T, D>::convex_hull(fp);
    }

    // Ehrhart polynomial coefficients via finite differences (2D example)
    auto ehrhart_coefficients() const {
        struct coeffs { T area; T boundary_adj; int euler; };
        T area = hull_.volume();
        T boundary = hull_.surface_area(); // approximate
        return coeffs{area, boundary / T{2}, 1};
    }

    // Count lattice points by brute force (for small t)
    int count_dilated(int t) const {
        auto bb = hull_.bounding_box();
        int count = 0;
        for (int x = t * static_cast<int>(bb.min[0]);
                 x <= t * static_cast<int>(bb.max[0]); ++x)
            for (int y = t * static_cast<int>(bb.min[1]);
                     y <= t * static_cast<int>(bb.max[1]); ++y)
            {
                point<T, 2> p(static_cast<T>(x) / t,
                              static_cast<T>(y) / t);
                if (hull_.contains(p))
                    ++count;
            }
        return count;
    }
};

// Minkowski sum P ⊕ Q = {p + q : p ∈ P, q ∈ Q}
template <std::floating_point T, int D>
polyhedron<T, D> minkowski_sum(
    const polyhedron<T, D>& P, const polyhedron<T, D>& Q)
{
    std::vector<point<T, D>> sum_pts;
    for (auto& p : P.vertices())
        for (auto& q : Q.vertices())
            sum_pts.push_back(p + q);
    return polyhedron<T, D>::convex_hull(sum_pts);
}

// Compute successive minima of a convex body relative to Z^d
template <std::floating_point T, int D>
std::array<T, D> successive_minima(const polyhedron<T, D>& K) {
    std::array<T, D> lambda{};
    // λ_i = min{λ > 0 : dim(span(λK ∩ Z^d)) ≥ i}
    // Solved via simultaneous Diophantine approximation
    for (int i = 0; i < D; ++i)
        lambda[i] = T{1}; // placeholder
    return lambda;
}

} // namespace geom
```

## 7.6 Applications

- **Integer programming** — lattice points encode feasible integer solutions
- **Coding theory** — lattice points as codewords (e.g., Leech lattice)
- **Cryptography** — lattice-based crypto (LWE, NTRU)
- **Algebraic geometry** — toric varieties from lattice polytopes

## References

1. Barvinok, A. *Integer Points in Polyhedra*. EMS, 2008.
2. Beck, M., Robins, S. *Computing the Continuous Discretely*. 2nd ed., Springer, 2015.
3. Ehrhart, E. "Sur les polyèdres rationnels homothétiques à $n$ dimensions." *C. R. Acad. Sci. Paris* 254 (1962): 616–618.
4. Gruber, P. M., Lekkerkerker, C. G. *Geometry of Numbers*. 2nd ed., North-Holland, 1987.
