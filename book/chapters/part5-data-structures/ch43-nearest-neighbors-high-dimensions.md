# Chapter 43: Nearest Neighbors in High Dimensions

## 43.1 Overview

The $k$-nearest neighbor ($k$-NN) problem asks: given a set of points $P \subset \mathbb{R}^d$, preprocess so that for any query $q$, the $k$ closest points in $P$ are reported. In low dimensions, $k$d-trees and related structures suffice. In high dimensions ($d \gg 10$), all structures suffer from the "curse of dimensionality," and approximate methods are needed.

## 43.2 Mathematical Background

Let $n = |P|$ and dimension $d$. Key results:

- **Exact NN**: $O(dn)$ by brute force; data structures have $\Theta(2^d)$ space or query time (or both) in the worst case.
- **Approximate NN** ($(1+\varepsilon)$-ANN): Find $p \in P$ such that $\|p - q\| \le (1+\varepsilon) \cdot \text{NN}(q)$.
- **Locality-sensitive hashing (LSH)**: Hash points so that collisions are more likely for nearby points. Achieves $O(n^{\rho})$ query with $\rho = 1/(1+\varepsilon)$ for $\ell_2$.
- **Randomized $k$d-trees**: Multiple randomized trees; $O(\log n)$ expected for moderate $d$.
- **Product quantization (PQ)**: Compress vectors into short codes for fast distance estimation.

The Johnson–Lindenstrauss lemma guarantees that $n$ points can be embedded into $O(\log n / \varepsilon^2)$ dimensions while preserving pairwise distances within $1\pm\varepsilon$.

## 43.3 Locality-Sensitive Hashing for $\ell_2$

```cpp
#include <geom/nvector.h>
#include <random>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <ranges>
#include <algorithm>
#include <span>

namespace geom {

template <std::floating_point T>
class L2LSH {
public:
    using Vector = NVector<T>;

    LSH(std::span<const Vector> points, size_t L = 24, size_t k = 16, T w = T{4})
        : L_{L}, k_{k}, w_{w}
    {
        points_.assign(points.begin(), points.end());
        build();
    }

    auto approximate_nn(Vector const& q) const -> std::pair<size_t, T> {
        auto best_dist = std::numeric_limits<T>::max();
        auto best_idx = size_t{};

        for (auto const& [gi, bucket] : tables_) {
            auto hash = hash_point(gi, q);
            auto it = bucket.find(hash);
            if (it == bucket.end()) continue;
            for (auto idx : it->second) {
                auto d = distance_sq(points_[idx], q);
                if (d < best_dist) {
                    best_dist = d;
                    best_idx = idx;
                }
            }
        }
        return {best_idx, std::sqrt(best_dist)};
    }

private:
    void build() {
        std::mt19937_64 rng{std::random_device{}()};
        std::normal_distribution<T> normal{0, 1};
        std::uniform_real_distribution<T> uniform{0, w_};

        for (size_t g = 0; g < L_; ++g) {
            // Generate k random projection vectors and offsets
            std::vector<Vector> a(k_);
            std::vector<T> b(k_);
            for (auto& v : a) {
                v = Vector::random(normal, rng, points_[0].size());
            }
            for (auto& bi : b) bi = uniform(rng);
            params_.push_back({std::move(a), std::move(b)});

            auto& bucket = tables_[g];
            for (auto const& [i, p] : points_ | std::views::enumerate) {
                auto h = hash_point(g, p);
                bucket[h].push_back(i);
            }
        }
    }

    size_t hash_point(size_t table_idx, Vector const& v) const {
        auto const& [a, b] = params_[table_idx];
        size_t hash = 0;
        for (size_t j = 0; j < k_; ++j) {
            auto val = std::floor((dot(a[j], v) + b[j]) / w_);
            hash = hash * 2147483647 + static_cast<size_t>(val);
        }
        return hash;
    }

    struct HashParams { std::vector<Vector> a; std::vector<T> b; };

    size_t L_, k_;
    T w_;
    std::vector<Vector> points_;
    std::vector<HashParams> params_;
    std::unordered_map<size_t, std::unordered_map<size_t, std::vector<size_t>>> tables_;
};

} // namespace geom
```

## 43.4 Randomized $k$d-Tree Forest

```cpp
namespace geom {

template <std::floating_point T>
class RandomizedKDTree {
public:
    using Vector = NVector<T>;

    RandomizedKDTree(std::span<const Vector> points, size_t n_trees = 8)
        : n_trees_{n_trees}
    {
        points_.assign(points.begin(), points.end());
        for (size_t t = 0; t < n_trees; ++t) {
            trees_.push_back(build(0, points_.size(), 0, t));
        }
    }

    auto approximate_knn(Vector const& q, size_t k) const -> std::vector<size_t> {
        // Priority queue of (distance, index) candidates
        struct Entry { T dist; size_t idx; };
        auto cmp = [](Entry const& a, Entry const& b) { return a.dist > b.dist; };
        std::priority_queue<Entry, std::vector<Entry>, decltype(cmp)> pq(cmp);
        std::unordered_set<size_t> seen;

        for (auto const& tree : trees_) {
            search(tree.get(), q, k, pq, seen);
        }

        std::vector<size_t> result;
        while (!pq.empty() && result.size() < k) {
            result.push_back(pq.top().idx);
            pq.pop();
        }
        return result;
    }

private:
    struct Node {
        Vector point;
        T split_val;
        int split_dim;
        std::unique_ptr<Node> left, right;
        bool leaf{false};
    };

    auto build(size_t l, size_t r, size_t depth, size_t seed) -> std::unique_ptr<Node> {
        if (l >= r) return nullptr;
        auto node = std::make_unique<Node>();
        if (r - l == 1) { node->leaf = true; node->point = points_[l]; return node; }

        // Randomly choose split dimension among top few widest dimensions
        auto dims = widest_dimensions(l, r, 5);
        std::mt19937 rng{static_cast<unsigned>(seed + depth)};
        std::uniform_int_distribution<size_t> dist{0, dims.size() - 1};
        auto split_dim = dims[dist(rng)];

        auto mid = l + (r - l) / 2;
        std::nth_element(points_.begin() + l, points_.begin() + mid,
                         points_.begin() + r,
                         [split_dim](Vector const& a, Vector const& b) {
                             return a[split_dim] < b[split_dim];
                         });
        node->split_dim = split_dim;
        node->split_val = points_[mid][split_dim];
        node->point = points_[mid];
        node->left  = build(l, mid, depth + 1, seed + 1);
        node->right = build(mid + 1, r, depth + 1, seed + 1);
        return node;
    }

    void search(Node const* node, Vector const& q, size_t k, auto& pq, auto& seen) const;

    auto widest_dimensions(size_t l, size_t r, size_t count) const -> std::vector<size_t>;

    std::vector<Vector> points_;
    std::vector<std::unique_ptr<Node>> trees_;
    size_t n_trees_;
};

} // namespace geom
```

## 43.5 Product Quantization

For large-scale search (millions of vectors), product quantization splits vectors into $m$ subvectors, each quantized with $k^*$ centroids, yielding $(k^*)^m$ possible codes and enabling fast approximate distance computation:

```cpp
namespace geom {

template <std::floating_point T>
class ProductQuantizer {
public:
    ProductQuantizer(size_t num_subquantizers, size_t num_centroids)
        : M_{num_subquantizers}, k_star_{num_centroids} {}

    void train(std::span<const NVector<T>> vectors);
    std::vector<uint8_t> encode(NVector<T> const& v) const;
    T approximate_distance(std::vector<uint8_t> const& code, NVector<T> const& q) const;

private:
    size_t M_, k_star_;
    std::vector<std::vector<NVector<T>>> centroids_; // M lists of k* centroids
};

} // namespace geom
```

## 43.6 References

1. Indyk, P., Motwani, R.: Approximate nearest neighbors: towards removing the curse of dimensionality. In: Proc. 30th STOC, pp. 604–613 (1998).
2. Andoni, A., Indyk, P.: Near-optimal hashing algorithms for approximate nearest neighbor in high dimensions. Commun. ACM 51(1), 117–122 (2008).
3. Muja, M., Lowe, D.G.: Fast approximate nearest neighbors with automatic algorithm configuration. In: Proc. VISAPP, pp. 331–340 (2009).
4. Jégou, H., Douze, M., Schmid, C.: Product quantization for nearest neighbor search. IEEE Trans. Pattern Anal. Mach. Intell. 33(1), 117–128 (2011).
5. Arya, S., Mount, D.M., Netanyahu, N.S., Silverman, R., Wu, A.Y.: An optimal algorithm for approximate nearest neighbor searching. J. ACM 45(6), 891–923 (1998).
6. Friedman, J.H., Bentley, J.L., Finkel, R.A.: An algorithm for finding best matches in logarithmic expected time. ACM Trans. Math. Softw. 3(3), 209–226 (1977).
