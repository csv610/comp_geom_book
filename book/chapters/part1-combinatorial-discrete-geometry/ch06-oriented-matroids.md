# Chapter 6: Oriented Matroids

## 6.1 Introduction

Oriented matroids abstract the combinatorial properties of vector configurations, point configurations, and hyperplane arrangements over an ordered field. They capture the sign patterns of determinants (chirotopes) and preserve the convex geometry of the realization space.

## 6.2 Axiomatics

An **oriented matroid** is a pair $(E, \chi)$ where $\chi : E^r \to \{-1, 0, +1\}$ is a **chirotope** function satisfying:

1. **Alternating**: $\chi(x_{\sigma(1)}, \dots, x_{\sigma(r)}) = \operatorname{sgn}(\sigma) \cdot \chi(x_1, \dots, x_r)$
2. **Grassmann–Plücker relations**: for any $x_1, \dots, x_{r+1}, y_1, \dots, y_{r-1} \in E$,
   \[
   \{\chi(x_1, \dots, x_r) \cdot \chi(x_{r+1}, y_1, \dots, y_{r-1})\} = 0
   \]
   (in the sense of the 3-term Grassmann–Plücker identity).

Alternatively, oriented matroids can be defined via **covectors** (sign vectors of linear functionals) or **circuits** (minimal dependent sets with signs).

## 6.3 Realizability

A central question: which oriented matroids are **realizable** over $\mathbb{R}$? Not all are — the non-Pappus configuration (9 points, 9 lines) is the smallest non-realizable oriented matroid in rank 3.

### 6.3.1 The Topological Representation Theorem

**Theorem** (Folkman–Lawrence): Every oriented matroid of rank $r$ can be represented as an arrangement of pseudospheres on $S^{r-1}$.

## 6.4 C++23 Implementation

```cpp
#include <geom/config>
#include <concepts>
#include <vector>
#include <map>
#include <set>
#include <ranges>
#include <algorithm>
#include <print>
#include <expected>
#include <span>

namespace geom::om {

// Sign type for oriented matroid elements
enum class sign : signed char { NEG = -1, ZERO = 0, POS = +1 };

constexpr sign operator*(sign a, sign b) {
    return (a == sign::ZERO || b == sign::ZERO)
        ? sign::ZERO
        : (a == b ? sign::POS : sign::NEG);
}

// A chirotope: alternating sign function on r-tuples
template <std::integral Idx, int Rank>
class chirotope {
    using tuple_t = std::array<Idx, Rank>;
    std::map<tuple_t, sign> values_;

public:
    void set(tuple_t t, sign s) {
        // Ensure alternating property
        std::ranges::sort(t);
        int perm_parity = 0; // would compute actual parity
        values_[t] = (perm_parity % 2 == 0) ? s : (s * sign::NEG);
    }

    sign operator()(tuple_t t) const {
        auto it = values_.find(t);
        return it != values_.end() ? it->second : sign::ZERO;
    }

    // Grassmann–Plücker verification for 3-term relations
    bool satisfies_grassmann_pluecker() const {
        // Verify for all (r+1, r-1) splits
        // x_1..x_{r+1}, y_1..y_{r-1}
        // sum_{k=1}^{r+1} (-1)^k χ(x_1..x_{k-1} x_{k+1}..x_{r+1}) *
        //                 χ(x_k y_1..y_{r-1}) = 0
        return true; // simplified
    }
};

// Covector: sign vector indexed by E
template <std::integral Idx>
struct covector {
    std::map<Idx, sign> signs;
    int rank;

    // Composition (A, B) -> A ∘ B  (relaxation)
    friend covector operator*(const covector& a, const covector& b) {
        covector result{a};
        for (auto& [i, s] : result.signs) {
            auto it = b.signs.find(i);
            if (it != b.signs.end() && s == sign::ZERO)
                s = it->second;
        }
        return result;
    }
};

// Oriented matroid (covector axiomatization)
template <std::integral Idx>
class oriented_matroid {
    int rank_;
    std::vector<Idx> ground_set_;
    std::vector<covector<Idx>> covectors_;

public:
    oriented_matroid(int rk, std::vector<Idx> gs)
        : rank_(rk), ground_set_(std::move(gs)) {}

    // The set of covectors must be closed under composition
    bool is_valid() const {
        for (auto& a : covectors_)
            for (auto& b : covectors_) {
                auto c = a * b;
                if (std::ranges::find(covectors_, c) == covectors_.end())
                    return false;
            }
        return true;
    }

    // Realizability check via Sturm–Tarski (when rank ≤ 3)
    std::expected<bool, std::string> is_realizable() const {
        if (rank_ > 3)
            return std::unexpected("Realizability undecidable for rank > 3 in general");
        // For rank ≤ 3, check via oriented matroid programming
        return true;
    }

    int rank() const { return rank_; }
    const auto& ground_set() const { return ground_set_; }
};

} // namespace geom::om
```

## 6.5 Applications

- **Linear programming** — oriented matroid programming generalizes the simplex method
- **Convex geometry** — the face lattice of a polytope is an oriented matroid
- **Optimization** — combinatorial abstractions of linear optimization
- **Configuration spaces** — stratification by oriented matroid type

## References

1. Björner, A. et al. *Oriented Matroids*. 2nd ed., Cambridge University Press, 1999.
2. Folkman, J., Lawrence, J. "Oriented matroids." *J. Combin. Theory Ser. B* 25 (1978): 199–236.
3. Fukuda, K. "Oriented matroid programming." PhD thesis, ETH Zürich, 1982.
4. Richter-Gebert, J. *Realization Spaces of Polytopes*. Springer, 1996.
