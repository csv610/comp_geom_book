# Chapter 17 — Face Numbers

## 17.1 Introduction

The **face numbers** \(f_k(P)\) count the \(k\)-dimensional faces of a \(d\)-polytope \(P\). The vector \((f_0, f_1, \dots, f_{d-1})\) is the **\(f\)-vector**. Understanding the possible \(f\)-vectors of polytopes is a central problem in discrete geometry, answered completely by the **\(g\)-theorem** for simplicial polytopes and the **generalized \(h\)-theorem** for rational polytopes.

## 17.2 Mathematical Background

### 17.2.1 The \(f\)-Vector and \(h\)-Vector

For a simplicial \(d\)-polytope, the **\(h\)-vector** is a linear transformation of the \(f\)-vector:

\[
h_k = \sum_{i=0}^k (-1)^{k-i} \binom{d-i}{k-i} f_{i-1}, \quad k = 0,\dots,d
\]

Conversely:

\[
f_{k-1} = \sum_{i=0}^k \binom{d-i}{k-i} h_i, \quad k = 0,\dots,d
\]

### 17.2.2 The Dehn-Sommerville Equations

For a simplicial \(d\)-polytope:

\[
h_k = h_{d-k}, \quad k = 0,\dots,d
\]

This is equivalent to the Dehn-Sommerville relations on the \(f\)-vector.

### 17.2.3 The \(g\)-Theorem

A sequence \((h_0,\dots,h_d)\) is the \(h\)-vector of a simplicial \(d\)-polytope iff:

1. **Dehn-Sommerville**: \(h_k = h_{d-k}\)
2. **\(g\)-conditions** (\(g_k = h_k - h_{k-1}\)): \(g_0 = 1\) and \(g_k \ge 0\) for \(1 \le k \le \lfloor d/2\rfloor\)
3. The sequence \(g\) is **\(M\)-** (Macaulay) or **\(S\)-** (Stanley) vector: there exists a multicomplex with \(g_k\) elements of dimension \(k\).

The necessity was proved by Stanley (upper bound conjecture) and sufficiency by Billera and Lee.

### 17.2.4 Upper Bound Theorem

Among all \(d\)-polytopes with \(n\) vertices, the **cyclic polytope** \(C(n,d)\) maximizes all face numbers simultaneously:

\[
f_k(C(n,d)) = \sum_{i=0}^{\lfloor d/2\rfloor} \binom{d+1}{2i+1-k} \binom{n-d-1+i}{i} \quad\text{for }0\le k<d/2
\]

### 17.2.5 Lower Bound Theorem

For a simplicial \(d\)-polytope with \(n\) vertices:

\[
f_k \ge \binom{d+1}{k+1} n - \binom{2d+2}{k+1}(d+1), \quad 1\le k\le d-1
\]

Equality holds for stacked polytopes.

## 17.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/polytope>
#include <vector>
#include <ranges>
#include <algorithm>
#include <numeric>
#include <print>
#include <cstdint>
#include <stdexcept>

namespace geom {

// f-vector type
using f_vector_t = std::vector<std::int64_t>;

// Convert f-vector to h-vector (simplicial polytopes)
constexpr auto f_to_h(
    std::span<std::int64_t const> f,
    int d) -> std::vector<std::int64_t>
{
    if (std::cmp_not_equal(f.size(), static_cast<std::size_t>(d)))
        throw std::invalid_argument{"f-vector must have d entries"};

    std::vector<std::int64_t> h(d + 1, 0);
    for (int k = 0; k <= d; ++k) {
        std::int64_t sum = 0;
        for (int i = 0; i <= k; ++i) {
            int sign = ((k - i) % 2 == 0) ? 1 : -1;
            sum += sign * binom(d - i, k - i) * f[i - 1 + 1]; // f_{i-1}
        }
        h[k] = sum;
    }
    return h;
}

// Convert h-vector to f-vector
constexpr auto h_to_f(
    std::span<std::int64_t const> h,
    int d) -> std::vector<std::int64_t>
{
    if (std::cmp_not_equal(h.size(), static_cast<std::size_t>(d + 1)))
        throw std::invalid_argument{"h-vector must have d+1 entries"};

    std::vector<std::int64_t> f(d, 0);
    for (int k = 0; k < d; ++k) {
        std::int64_t sum = 0;
        for (int i = 0; i <= k; ++i) {
            sum += binom(d - i, k - i) * h[i];
        }
        f[k] = sum; // f_{k-1}
    }
    return f;
}

// Check Dehn-Sommerville symmetries
constexpr auto check_dehn_sommerville_h(
    std::span<std::int64_t const> h) -> bool
{
    auto d = static_cast<int>(h.size()) - 1;
    for (int k = 0; k <= d; ++k) {
        if (h[k] != h[d - k]) return false;
    }
    return true;
}

// Compute g-vector from h-vector
constexpr auto g_vector(
    std::span<std::int64_t const> h) -> std::vector<std::int64_t>
{
    std::vector<std::int64_t> g(h.size(), 0);
    g[0] = 1;
    for (std::size_t k = 1; k < h.size(); ++k) {
        g[k] = h[k] - h[k - 1];
    }
    return g;
}

// Upper Bound Theorem: maximum f_{k} for d-polytope with n vertices
constexpr auto upper_bound_fk(
    int d, int n, int k) -> std::int64_t
{
    // Cyclic polytope formula
    if (k >= d) return 0;
    std::int64_t result = 0;
    for (int i = 0; i <= d / 2; ++i) {
        int entry = 2 * i + 1 - k;
        if (entry >= 0 && entry <= d + 1) {
            result += binom(d + 1, entry) * binom(n - d - 1 + i, i);
        }
    }
    return result;
}

// Binomial coefficient (constexpr)
constexpr auto binom(int n, int k) -> std::int64_t {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    // Use symmetry for efficiency
    if (k > n - k) k = n - k;
    std::int64_t result = 1;
    for (int i = 1; i <= k; ++i) {
        result = result * (n - k + i) / i;
    }
    return result;
}

// Concept for a type with an f-vector
template <typename T>
concept has_f_vector = requires(T const& t) {
    { t.f_vector() } -> std::same_as<f_vector_t>;
    { t.dimension() } -> std::integral;
};

// Print f-vector and derived quantities
constexpr auto print_f_vector(
    std::span<std::int64_t const> f,
    int d) -> void
{
    std::print("f-vector: [");
    for (auto [i, val] : f | std::views::enumerate) {
        if (i > 0) std::print(", ");
        std::print("f_{}={}", i, val);
    }
    std::println("]");

    auto h = f_to_h(f, d);
    std::print("h-vector: [");
    for (int k = 0; k <= d; ++k) {
        if (k > 0) std::print(", ");
        std::print("h_{}={}", k, h[k]);
    }
    std::println("]");
    std::println("Dehn-Sommerville satisfied: {}",
                 check_dehn_sommerville_h(h));

    auto g = g_vector(h);
    std::print("g-vector: [");
    for (std::size_t k = 0; k < g.size(); ++k) {
        if (k > 0) std::print(", ");
        std::print("g_{}={}", k, g[k]);
    }
    std::println("]");
}

} // namespace geom
```

## 17.4 Example: Face Number Analysis

```cpp
#include <geom/face-numbers>
#include <print>

int main() {
    // Cyclic polytope C(6,3): a 3-polytope with 6 vertices
    int d = 3;
    int n = 6;

    std::println("=== Cyclic polytope C({},{}) ===", n, d);
    std::println("f_0 (vertices) = {}", n);
    std::println("f_1 (edges)   = {}", geom::upper_bound_fk(d, n, 1));
    std::println("f_2 (facets)  = {}", geom::upper_bound_fk(d, n, 2));

    // f-vector of a cube: (8, 12, 6)
    std::println("\n=== Cube f-vector ===");
    std::vector<std::int64_t> cube_f = {8, 12, 6};
    geom::print_f_vector(cube_f, d);

    // f-vector of a tetrahedron: (4, 6, 4)
    std::println("\n=== Tetrahedron f-vector ===");
    std::vector<std::int64_t> tetra_f = {4, 6, 4};
    geom::print_f_vector(tetra_f, d);

    // Test Upper Bound Theorem
    std::println("\n=== Upper Bound f_1 for d=3, n=10 ===");
    auto max_edges = geom::upper_bound_fk(3, 10, 1);
    std::println("Max edges: {}", max_edges);
}
```

## References

[1] Stanley, R. P. "The Upper Bound Conjecture and Cohen-Macaulay Rings." *Studies in Applied Mathematics*, 54:135–142, 1975.

[2] Billera, L. J. & Lee, C. W. "A proof of the sufficiency of McMullen's conditions for \(f\)-vectors of simplicial convex polytopes." *Journal of Combinatorial Theory, Series A*, 31(3):237–255, 1981.

[3] McMullen, P. "The numbers of faces of simplicial polytopes." *Israel Journal of Mathematics*, 9(4):559–570, 1971.

[4] Ziegler, G. M. *Lectures on Polytopes*. Springer, 1995.

[5] Henk, M., Richter-Gebert, J., & Ziegler, G. M. "Basic Properties of Convex Polytopes." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
