# Chapter 8: Low-Distortion Embeddings

## 8.1 Introduction

A **low-distortion embedding** maps points from one metric space into another (typically $\ell_2$ or $\ell_1$) while approximately preserving distances. The **distortion** (or **bi-Lipschitz constant**) of an embedding $f : X \to Y$ is:

\[
\operatorname{dist}(f) = \sup_{x \neq y} \frac{\|f(x) - f(y)\|_Y}{\|x - y\|_X}
\cdot \sup_{x \neq y} \frac{\|x - y\|_X}{\|f(x) - f(y)\|_Y}
\]

## 8.2 Johnson–Lindenstrauss Lemma

The cornerstone result: any set of $n$ points in a high-dimensional Euclidean space can be embedded into $O(\log n / \varepsilon^2)$ dimensions with distortion $1 + \varepsilon$.

**Lemma** (Johnson–Lindenstrauss): For any $\varepsilon \in (0, 1)$ and any set $P \subset \mathbb{R}^d$ of size $n$, there exists a linear map $f : \mathbb{R}^d \to \mathbb{R}^k$ with $k = O(\varepsilon^{-2} \log n)$ such that for all $x, y \in P$:

\[
(1 - \varepsilon) \|x - y\|^2 \le \|f(x) - f(y)\|^2 \le (1 + \varepsilon) \|x - y\|^2
\]

## 8.3 Bourgain's Theorem

**Bourgain's theorem** states that any $n$-point metric space embeds into $\ell_2$ with distortion $O(\log n)$, and this is tight for expander graphs.

## 8.4 Assouad's Theorem

For doubling metric spaces, Assouad's theorem gives a dimension-independent embedding into $\ell_2$ with bounded distortion.

## 8.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/metric>
#include <concepts>
#include <vector>
#include <span>
#include <ranges>
#include <random>
#include <algorithm>
#include <print>
#include <cmath>

namespace geom {

// Johnson–Lindenstrauss random projection matrix
template <std::floating_point T>
class jl_embedding {
    int d_in_;
    int d_out_;
    std::vector<T> proj_; // d_out × d_in matrix (row-major)

public:
    jl_embedding(int d_in, int d_out, unsigned seed = 42)
        : d_in_(d_in), d_out_(d_out), proj_(d_out * d_in)
    {
        std::mt19937 rng{seed};
        std::normal_distribution<T> dist(T{0}, T{1});
        for (auto& v : proj_)
            v = dist(rng) / std::sqrt(static_cast<T>(d_out));
    }

    // Project a single point
    point<T, dynamic> operator()(const point<T, dynamic>& p) const {
        point<T, dynamic> result(d_out_);
        for (int i = 0; i < d_out_; ++i) {
            T sum = T{0};
            for (int j = 0; j < d_in_; ++j)
                sum += proj_[i * d_in_ + j] * p[j];
            result[i] = sum;
        }
        return result;
    }

    // Project a dataset
    std::vector<point<T, dynamic>> project(
        std::span<const point<T, dynamic>> pts) const
    {
        std::vector<point<T, dynamic>> result;
        result.reserve(pts.size());
        for (auto& p : pts)
            result.push_back((*this)(p));
        return result;
    }

    static int recommend_dimension(int n, T epsilon = T{0.1}) {
        return static_cast<int>(
            std::ceil(4.0 * std::log(static_cast<T>(n))
                / (epsilon * epsilon / T{2} - epsilon * epsilon * epsilon / T{3})));
    }
};

// Bourgain embedding via random subsets
template <std::floating_point T>
std::vector<std::vector<T>> bourgain_embedding(
    std::span<const std::vector<T>> dist_matrix)
{
    int n = static_cast<int>(dist_matrix.size());
    int k = static_cast<int>(std::ceil(std::log2(n)));

    std::vector<std::vector<T>> embedding(n, std::vector<T>(k, T{0}));
    std::mt19937 rng{42};

    // Sample random subsets and compute distances
    for (int j = 0; j < k; ++j) {
        for (int i = 0; i < n; ++i) {
            T min_dist = std::numeric_limits<T>::max();
            for (int t = 0; t < n; ++t) {
                if (dist_matrix[i][t] < min_dist)
                    min_dist = dist_matrix[i][t];
            }
            embedding[i][j] = min_dist;
        }
    }
    return embedding;
}

// Compute distortion of an embedding
template <std::floating_point T>
T compute_distortion(
    std::span<const point<T, dynamic>> original,
    std::span<const point<T, dynamic>> embedded)
{
    int n = static_cast<int>(original.size());
    T max_expand = T{0}, max_contract = T{1};
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            T d_orig = distance(original[i], original[j]);
            T d_emb  = distance(embedded[i], embedded[j]);
            if (d_orig > T{0}) {
                T ratio = d_emb / d_orig;
                max_expand = std::max(max_expand, ratio);
                max_contract = std::min(max_contract, ratio);
            }
        }
    }
    return max_expand / max_contract;
}

} // namespace geom
```

## 8.6 Applications

- **Dimensionality reduction** — preprocessing for KNN, clustering, SVM
- **Approximate nearest neighbor search** — LSH via JL embeddings
- **Graph sparsification** — embedding graph metrics into trees
- **Compressed sensing** — restricted isometry property (RIP)

## References

1. Bourgain, J. "On Lipschitz embedding of finite metric spaces in Hilbert space." *Israel J. Math.* 52.1 (1985): 46–52.
2. Johnson, W. B., Lindenstrauss, J. "Extensions of Lipschitz mappings into a Hilbert space." *Contemp. Math.* 26 (1984): 189–206.
3. Matoušek, J. *Lectures on Discrete Geometry*. Springer, 2002.
4. Indyk, P., Motwani, R. "Approximate nearest neighbors." *STOC* (1998): 604–613.
