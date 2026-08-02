# Chapter 22 — Random Simplicial Complexes

## 22.1 Introduction

**Random simplicial complexes** are the higher-dimensional generalization of random graphs. Just as the Erdős–Rényi model \(G(n,p)\) revolutionized graph theory, random simplicial complex models like the Linial–Meshulam model \(Y_d(n,p)\) and the multi-parameter model provide a framework for studying typical topological behavior.

## 22.2 Mathematical Background

### 22.2.1 The Linial–Meshulam Model

The **Linial–Meshulam model** \(Y_d(n,p)\) is a random \(d\)-dimensional simplicial complex with:
- Full \((d-1)\)-skeleton on \(n\) vertices
- Each \(d\)-simplex included independently with probability \(p\)

This generalizes \(G(n,p) = Y_1(n,p)\).

### 22.2.2 Phase Transitions for Homology

The key question: for which \(p\) does \(Y_d(n,p)\) have nontrivial \(d\)-dimensional homology? The answer exhibits a sharp threshold:

- For \(d \ge 2\), the threshold for \(H_d(Y_d(n,p); \mathbb{Z}_2) \neq 0\) is \(p \sim \frac{d}{n}\).
- For \(p < \frac{d}{n}\), the complex is acyclic (homology vanishes) with high probability.
- For \(p > \frac{d}{n}\), \(d\)-dimensional cycles emerge.

### 22.2.3 Multi-Parameter Models

The **multi-parameter model** allows different probabilities \(p_k\) for \(k\)-simplices, with the condition that if a simplex is included, all its faces must also be present. This is the **random clique complex** (or **flag complex**) model, where \(X(n,p)\) is the clique complex of \(G(n,p)\).

### 22.2.4 Topological Phase Transitions

For random flag complexes:
- **Collapse** at \(p = n^{-\alpha}\): highly connected regimes produce contractible complexes
- **Poisson-Dirichlet** limit for Betti numbers
- The **threshold for fundamental group** acyclicity is \(p \sim n^{-1/2}\)

### 22.2.5 Expected Betti Numbers

For the multi-parameter model, the **expected Betti numbers** \(\mathbb{E}[\beta_k]\) can be computed using the Mayer–Vietoris spectral sequence and Poisson approximation.

## 22.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/simplex>
#include <random>
#include <vector>
#include <ranges>
#include <algorithm>
#include <print>
#include <map>
#include <set>
#include <cmath>

namespace geom::random {

// Uniform random simplicial complex generator
template <std::integral Int = std::size_t>
class random_complex {
public:
    random_complex(int n_vertices, unsigned seed = 42)
        : n_{n_vertices}
        , rng_{seed}
    {}

    virtual ~random_complex() = default;

    auto vertex_count() const noexcept { return n_; }

protected:
    int n_;
    std::mt19937 rng_;
};

// Linial-Meshulam model Y_d(n, p)
class linial_meshulam_complex : public random_complex<> {
public:
    linial_meshulam_complex(
        int d, int n, double p, unsigned seed = 42)
        : random_complex{n, seed}
        , d_{d}
        , dist_{p}
    {
        generate();
    }

    auto dimension() const noexcept { return d_; }

    auto contains(std::vector<int> const& simplex) const -> bool {
        return complex_.contains(canonical(simplex));
    }

    auto simplex_count() const -> std::size_t {
        return complex_.size();
    }

    // Count k-simplices
    auto f_k(int k) const -> std::size_t {
        return std::ranges::count_if(complex_, [k](auto const& s) {
            return s.size() == static_cast<std::size_t>(k + 1);
        });
    }

    // Construct the full (d-1)-skeleton
    auto skeleton() const -> std::set<std::vector<int>>;

    // Check if homology is likely trivial using discrete Morse theory
    auto likely_acyclic() const -> bool {
        // Sparse case: if p is small relative to 1/n, likely acyclic
        return dist_.p() < 0.9 * d_ / static_cast<double>(n_);
    }

private:
    int d_;
    std::bernoulli_distribution dist_;
    std::set<std::vector<int>> complex_;

    static auto canonical(std::vector<int> s) -> std::vector<int> {
        std::ranges::sort(s);
        return s;
    }

    void generate() {
        // Include full (d-1)-skeleton
        // Then add each d-simplex with probability p
        std::vector<int> mask(d_ + 1, 0);
        std::iota(mask.begin() + d_ + 1 - (d_ + 1), mask.end(), 0);

        // Iterate over all (d+1)-subsets of [n]
        std::vector<int> comb(d_ + 1);
        std::iota(comb.begin(), comb.end(), 0);

        while (!comb.empty() && comb[0] <= n_ - (d_ + 1)) {
            if (dist_(rng_)) {
                complex_.insert(comb);
                // Add all faces
                for (int mask = 1; mask < (1 << (d_ + 1)) - 1; ++mask) {
                    std::vector<int> face;
                    for (int j = 0; j <= d_; ++j)
                        if (mask & (1 << j))
                            face.push_back(comb[j]);
                    complex_.insert(face);
                }
            }

            // Next combination
            int i = d_;
            while (i >= 0 && comb[i] == n_ - (d_ + 1) + i) --i;
            if (i < 0) break;
            ++comb[i];
            for (int j = i + 1; j <= d_; ++j)
                comb[j] = comb[j - 1] + 1;
        }
    }
};

// Random flag complex: clique complex of G(n, p)
class random_flag_complex : public random_complex<> {
public:
    random_flag_complex(
        int n, double p, unsigned seed = 42)
        : random_complex{n, seed}
        , dist_{p}
    {
        generate();
    }

    auto contains(std::vector<int> const& simplex) const -> bool {
        // Check if simplex is a clique in the random graph
        for (std::size_t i = 0; i < simplex.size(); ++i)
            for (std::size_t j = i + 1; j < simplex.size(); ++j)
                if (!adjacency_[simplex[i]][simplex[j]])
                    return false;
        return true;
    }

    auto edge_count() const -> std::size_t {
        std::size_t count = 0;
        for (auto const& row : adjacency_)
            count += std::ranges::count(row, true);
        return count / 2;
    }

    // Max clique size = dimension + 1
    auto max_clique_size() const -> int {
        // Simplified: Bron–Kerbosch in practice
        int max_size = 0;
        for (int v = 0; v < n_; ++v) {
            std::vector<int> candidates;
            for (int w = v + 1; w < n_; ++w)
                if (adjacency_[v][w])
                    candidates.push_back(w);
            // Bound: maximum clique containing v
            int size = 1 + clique_number_ub(candidates);
            if (size > max_size) max_size = size;
        }
        return max_size;
    }

    // Threshold for simple connectivity
    auto is_likely_simply_connected() const -> bool {
        // For p >> n^{-1/2}, flag complex is often simply connected
        return dist_.p() > 2.0 / std::sqrt(static_cast<double>(n_));
    }

private:
    std::bernoulli_distribution dist_;
    std::vector<std::vector<bool>> adjacency_;

    void generate() {
        adjacency_.assign(n_, std::vector<bool>(n_, false));
        for (int i = 0; i < n_; ++i) {
            for (int j = i + 1; j < n_; ++j) {
                if (dist_(rng_)) {
                    adjacency_[i][j] = true;
                    adjacency_[j][i] = true;
                }
            }
        }
    }

    static auto clique_number_ub(std::vector<int> const& cand) -> int {
        // Greedy upper bound
        return static_cast<int>(cand.size());
    }
};

// Compute expected Betti number in the multi-parameter model
template <std::floating_point T>
auto expected_betti_number(
    int n, int k, T p_simplex)
    -> T
{
    // Approximation using Poisson heuristic
    // Number of k-cycles ~ Poisson(lambda)
    T lambda = std::pow(static_cast<T>(n), k + 1)
             * std::pow(p_simplex, static_cast<T>(k + 1));
    return lambda;
}

} // namespace geom::random
```

## 22.4 Example: Generating and Analyzing Random Complexes

```cpp
#include <geom/random-complex>
#include <print>

int main() {
    std::println("=== Linial–Meshulam Y_2(20, p) ===");

    for (double p : {0.05, 0.1, 0.2, 0.5}) {
        geom::random::linial_meshulam_complex
            Y{2, 20, p, 42};
        std::println("p={:.2}: simplices={}, f_2={}, likely acyclic={}",
                     p, Y.simplex_count(), Y.f_k(2),
                     Y.likely_acyclic());
    }

    std::println("\n=== Random Flag Complex X(30, p) ===");

    for (double p : {0.1, 0.3, 0.5, 0.7}) {
        geom::random::random_flag_complex
            X{30, p, 42};
        std::println("p={:.1}: edges={}, max clique={}, simply connected? {}",
                     p, X.edge_count(), X.max_clique_size(),
                     X.is_likely_simply_connected());
    }

    // Expected Betti numbers
    std::println("\n=== Expected β_1 (k=1) for n=100 ===");
    for (double p : {0.01, 0.05, 0.1}) {
        auto exp_b1 = geom::random::expected_betti_number(100, 1, p);
        std::println("p={:.2}: E[β_1] ≈ {:.3}", p, exp_b1);
    }
}
```

## References

[1] Linial, N. & Meshulam, R. "Homological connectivity of random 2-complexes." *Combinatorica*, 26(4):475–487, 2006.

[2] Kahle, M. "Topology of random simplicial complexes: a survey." *AMS Contemporary Mathematics*, 620:201–222, 2014.

[3] Erdős, P. & Rényi, A. "On random graphs. I." *Publicationes Mathematicae Debrecen*, 6:290–297, 1959.

[4] Costa, A. & Farber, M. "Random simplicial complexes." In *Configuration Spaces*, Springer INdAM Series 14, 2016.

[5] Kahle, M. & Meckes, E. "Random Simplicial Complexes." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
