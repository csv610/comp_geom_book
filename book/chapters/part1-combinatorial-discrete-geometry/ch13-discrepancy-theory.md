# Chapter 13: Discrepancy Theory

## 13.1 Introduction

Discrepancy theory studies how uniformly a finite set of points can approximate a continuous distribution. For a set $P \subset [0,1]^d$, the **discrepancy** measures the maximum deviation between the fraction of points in an axis-aligned box $B$ and the volume of $B$:

\[
D(P) = \sup_{B \subset [0,1]^d} \left| \frac{|P \cap B|}{|P|} - \operatorname{vol}(B) \right|
\]

## 13.2 Key Results

### 13.2.1 Van der Corput Sequence

The **van der Corput sequence** in base $b$ is a low-discrepancy sequence on $[0,1]$ with discrepancy $O((\log n)/n)$.

### 13.2.2 Koksma–Hlawka Inequality

The error of quasi-Monte Carlo integration is bounded by the discrepancy of the sampling points times the variation of the integrand:

\[
\left| \frac{1}{n} \sum_{i=1}^n f(x_i) - \int_{[0,1]^d} f(x)\,dx \right| \le V(f) \cdot D(P)
\]

### 13.2.3 Beck–Fiala Theorem

For any set system with set sizes bounded by $t$, there exists a 2-coloring with discrepancy at most $2t - 1$. Spencer's "six standard deviations suffice" theorem: any set system on $n$ elements has discrepancy at most $6\sqrt{n}$.

## 13.3 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/box>
#include <concepts>
#include <vector>
#include <span>
#include <ranges>
#include <algorithm>
#include <print>
#include <random>
#include <numeric>
#include <functional>

namespace geom {

// Compute star discrepancy of a point set in [0,1]^d
// (simplified: 2D Monte Carlo estimate)
template <std::floating_point T>
T star_discrepancy(std::span<const point<T, 2>> pts, int samples = 10000) {
    int n = static_cast<int>(pts.size());
    std::mt19937 rng{42};
    std::uniform_real_distribution<T> dist(T{0}, T{1});

    T max_diff = T{0};
    for (int s = 0; s < samples; ++s) {
        // Random axis-aligned box anchored at origin
        T x = dist(rng), y = dist(rng);
        int count = 0;
        for (auto& p : pts)
            if (p.x() <= x && p.y() <= y)
                ++count;
        T fraction = static_cast<T>(count) / static_cast<T>(n);
        T volume = x * y;
        max_diff = std::max(max_diff, std::abs(fraction - volume));
    }
    return max_diff;
}

// Van der Corput sequence in base b
class van_der_corput {
    int base_;
    int n_ = 0;

public:
    explicit van_der_corput(int base = 2) : base_(base) {}

    double next() {
        ++n_;
        double result = 0.0;
        double denom = 1.0;
        int i = n_;
        while (i > 0) {
            denom *= base_;
            result += (i % base_) / denom;
            i /= base_;
        }
        return result;
    }
};

// Halton sequence in d dimensions
template <std::floating_point T>
class halton_sequence {
    std::vector<van_der_corput> seqs_;
    int n_ = 0;

public:
    // First d primes as bases
    halton_sequence(int d) {
        std::vector<int> primes = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
        for (int i = 0; i < d; ++i)
            seqs_.emplace_back(primes[i]);
    }

    point<T, dynamic> next() {
        point<T, dynamic> p(seqs_.size());
        for (size_t i = 0; i < seqs_.size(); ++i)
            p[i] = static_cast<T>(seqs_[i].next());
        ++n_;
        return p;
    }
};

// Compute discrepancy of a 2-coloring (Beck–Fiala style)
template <typename T>
std::pair<int, int> coloring_discrepancy(
    std::span<const std::vector<int>> set_system,
    std::span<const int> colors_on_elements)
{
    int max_pos = 0, max_neg = 0;
    for (auto& set : set_system) {
        int sum = 0;
        for (int elem : set)
            sum += colors_on_elements[elem]; // +1 or -1
        if (sum > max_pos) max_pos = sum;
        if (-sum > max_neg) max_neg = -sum;
    }
    return {max_pos, max_neg};
}

// Greedy low-discrepancy coloring
template <typename T>
std::vector<int> greedy_coloring(
    std::span<const std::vector<int>> set_system, int n)
{
    std::vector<int> coloring(n, 0);
    std::vector<int> set_sums(set_system.size(), 0);

    for (int elem = 0; elem < n; ++elem) {
        // Assign color (+1 or -1) that minimizes max set discrepancy
        int candidate = +1;
        int best_penalty = std::numeric_limits<int>::max();
        for (int col : {+1, -1}) {
            int penalty = 0;
            for (size_t s = 0; s < set_system.size(); ++s)
                if (std::ranges::contains(set_system[s], elem))
                    penalty = std::max(penalty,
                        std::abs(set_sums[s] + col));
            if (penalty < best_penalty) {
                best_penalty = penalty;
                candidate = col;
            }
        }
        coloring[elem] = candidate;
        for (size_t s = 0; s < set_system.size(); ++s)
            if (std::ranges::contains(set_system[s], elem))
                set_sums[s] += candidate;
    }
    return coloring;
}

} // namespace geom
```

## 13.4 Applications

- **Quasi-Monte Carlo methods** — numerical integration with low-discrepancy sequences
- **Computer graphics** — sampling patterns for rendering
- **Coding theory** — low-discrepancy colorings for distributed storage
- **Fair division** — apportionment and balanced allocations

## References

1. Beck, J., Chen, W. W. L. *Irregularities of Distribution*. Cambridge University Press, 1987.
2. Beck, J., Sós, V. T. "Discrepancy theory." *Handbook of Combinatorics*. Elsevier, 1995.
3. Chazelle, B. *The Discrepancy Method*. Cambridge University Press, 2000.
4. Niederreiter, H. *Random Number Generation and Quasi-Monte Carlo Methods*. SIAM, 1992.
