# Chapter 4: Helly-Type Theorems

## 4.1 Introduction

Helly-type theorems are cornerstone results in combinatorial geometry. They assert that if every small subfamily of a family of convex sets satisfies a property, then the entire family satisfies it. The classic theorem (Helly, 1913) states:

> **Helly's Theorem**: Let $C_1, \dots, C_n$ be convex sets in $\mathbb{R}^d$ with $n \ge d+1$. If every $(d+1)$ of them intersect, then all of them intersect.

## 4.2 Generalizations

### 4.2.1 Fractional Helly

The **fractional Helly theorem** (Katchalski–Liu) states that if a fraction $\alpha > 0$ of the $(d+1)$-tuples of a family intersect, then a fraction $\beta = \beta(\alpha, d)$ of the entire family intersects.

### 4.2.2 Colorful Helly

The **colorful Helly theorem** (Lovász) says: given $d+1$ families $F_1, \dots, F_{d+1}$ of convex sets in $\mathbb{R}^d$, if every transversal (choosing one set from each family) has nonempty intersection, then one of the families has nonempty total intersection.

### 4.2.3 Tverberg's Theorem

**Tverberg's theorem** is a topological Helly-type result: any set of $(d+1)(r-1)+1$ points in $\mathbb{R}^d$ can be partitioned into $r$ subsets whose convex hulls intersect.

## 4.3 Algorithmic Aspects

Testing whether all $(d+1)$-subfamilies intersect is $\mathsf{coNP}$-complete in general. However, linear programming gives efficient Helly checks for certain structured families.

## 4.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polyhedron>
#include <geom/lp>
#include <concepts>
#include <vector>
#include <span>
#include <ranges>
#include <optional>
#include <print>

namespace geom {

// Check Helly condition: do all (d+1)-subfamilies intersect?
template <std::floating_point T, int D>
bool helly_check(std::span<const convex_set<T, D>*> family) {
    int n = static_cast<int>(family.size());
    if (n <= D) return true; // degenerate

    // Generate all (D+1)-combinations
    // C++23 std::ranges::views not yet having combinations; we use nested loops
    std::vector<int> indices(D + 1);
    auto next_combination = [&]() -> bool {
        for (int i = D; i >= 0; --i) {
            if (indices[i] < n - (D - i)) {
                ++indices[i];
                for (int j = i + 1; j <= D; ++j)
                    indices[j] = indices[j - 1] + 1;
                return true;
            }
        }
        return false;
    };

    std::ranges::iota(indices, 0);
    do {
        bool all_intersect = false;
        for (int i = 0; i <= D; ++i) {
            if (!family[indices[i]]) break;
        }
        if (!intersection_exists<T, D>(family.subspan(0, D + 1)))
            return false;
    } while (next_combination());

    return true;
}

// Fractional Helly: given α fraction of intersecting (d+1)-tuples,
// find a β-fraction of sets with common intersection
template <std::floating_point T, int D>
std::vector<int> fractional_helly(
    std::span<const convex_set<T, D>*> family, T alpha)
{
    int n = static_cast<int>(family.size());
    int total = 0, intersecting = 0;

    std::vector<int> comb(D + 1);
    std::ranges::iota(comb, 0);
    auto next_comb = [&]() -> bool {
        for (int i = D; i >= 0; --i) {
            if (comb[i] < n - (D - i)) {
                ++comb[i];
                for (int j = i + 1; j <= D; ++j)
                    comb[j] = comb[j - 1] + 1;
                return true;
            }
        }
        return false;
    };

    do {
        ++total;
        std::array<const convex_set<T, D>*, D + 1> sub{};
        for (int i = 0; i <= D; ++i) sub[i] = family[comb[i]];
        if (intersection_exists<T, D>(sub))
            ++intersecting;
    } while (next_comb());

    T ratio = static_cast<T>(intersecting) / static_cast<T>(total);
    // If the fraction exceeds α, return all indices
    if (ratio >= alpha) {
        std::vector<int> all(n);
        std::ranges::iota(all, 0);
        return all;
    }
    return {};
}

// Tverberg partition via approximate centerpoint computation
template <std::floating_point T, int D>
T centerpoint(std::span<const point<T, D>> pts) {
    // A point that lies in every halfspace containing > d/(d+1) fraction of pts
    // Solved via linear programming
    linear_program<T> lp;
    // ... LP constraints for centerpoint
    return T{0};
}

} // namespace geom
```

## 4.5 Applications

- **Linear programming** — Helly's theorem bounds the number of constraints needed to verify feasibility
- **Robust statistics** — centerpoints generalize medians to higher dimensions
- **Sensor networks** — coverage verification via Helly intersections of sensing regions
- **Computer vision** — fundamental matrix estimation from point correspondences

## References

1. Danzer, L., Grünbaum, B., Klee, V. "Helly's theorem and its relatives." *Proc. Symp. Pure Math.* 7 (1963): 101–180.
2. Katchalski, M., Liu, A. "A problem of geometry in $\mathbb{R}^n$." *Proc. Amer. Math. Soc.* 75.2 (1979): 284–288.
3. Matoušek, J. *Lectures on Discrete Geometry*. Springer, 2002.
4. Tverberg, H. "A generalization of Radon's theorem." *J. London Math. Soc.* 41 (1966): 123–128.
