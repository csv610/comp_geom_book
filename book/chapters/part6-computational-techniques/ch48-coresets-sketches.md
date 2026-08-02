# Chapter 48: Coresets and Sketches

## 48.1 Overview

Coresets are small weighted subsets of a dataset that approximate key geometric properties (extent, clustering cost, shape) to within $1 \pm \varepsilon$ for any query in a family. Sketches are concise data structures that support specific geometric queries (e.g., $\ell_p$ norms, frequency moments) using limited memory.

## 48.2 Mathematical Background

Let $P \subset \mathbb{R}^d$ be a set of $n$ points. A **coreset** $C \subset P$ with weights $w: C \to \mathbb{R}^+$ is an $\varepsilon$-coreset for a function $f$ if for all queries $Q$ in a family:

$$(1 - \varepsilon) f(P, Q) \le f_w(C, Q) \le (1 + \varepsilon) f(P, Q)$$

Key results:

- **$k$-center / $k$-median coresets**: Bădoiu–Har-Peled–Indyk: $O(k/\varepsilon^d)$ size.
- **Streaming $k$-median**: Guha–Meyerson–Mishra–Motwani–O'Callaghan: $O(k \log n)$ memory.
- **Directional width coreset**: Agarwal–Har-Peled–Varadarajan: $O(1/\varepsilon^{(d-1)/2})$ points.
- **Fréchet distance coresets**: Driemel–Har-Peled–Wenk: simplification of polygonal curves preserving near-optimal Fréchet distance.

**Sketches** include:
- **Count-min sketch**: Approximate frequency estimation in a data stream.
- **AMS sketch**: Estimate $\ell_2$ norm using Johnson–Lindenstrauss random projections.
- **SimHash / LSH-based sketches**: Approximate cosine similarity.

## 48.3 $k$-Center Coreset (Bădoiu–Har-Peled–Indyk)

```cpp
#include <geom/point2.h>
#include <geom/nvector.h>
#include <vector>
#include <random>
#include <algorithm>
#include <ranges>
#include <span>
#include <cmath>
#include <concepts>

namespace geom {

template <std::floating_point T>
class KCenterCoreset {
public:
    using Point = NVector<T>;

    KCenterCoreset(size_t k, T eps, std::span<const Point> points)
        : k_{k}, eps_{eps}
    {
        points_.assign(points.begin(), points.end());
        build();
    }

    auto const& coreset() const noexcept { return coreset_; }
    auto const& weights() const noexcept { return weights_; }

    auto evaluate(std::span<const Point> centers) const -> T {
        // Weighted sum of distances to nearest center
        T result = 0;
        for (auto const& [i, p] : coreset_ | std::views::enumerate) {
            T min_d = std::numeric_limits<T>::max();
            for (auto const& c : centers) {
                min_d = std::min(min_d, distance(p, c));
            }
            result += weights_[i] * min_d;
        }
        return result;
    }

private:
    void build() {
        // Bădoiou–Har-Peled–Indyk algorithm
        // 1. Compute an approximate k-center clustering
        auto centers = approx_k_center();

        // 2. For each cluster, sample points based on distance from center
        auto assigned = assign_to_centers(centers);

        std::mt19937 rng{std::random_device{}()};
        coreset_.clear();
        weights_.clear();

        for (size_t c = 0; c < centers.size(); ++c) {
            auto const& cluster = assigned[c];
            auto const& center = centers[c];
            // Sort by distance from center
            std::vector<T> dists;
            for (auto idx : cluster) {
                dists.push_back(distance(points_[idx], center));
            }
            std::ranges::sort(dists);

            auto m = static_cast<size_t>(
                std::ceil(std::log(cluster.size()) / eps_));
            m = std::min(m, cluster.size());

            for (size_t j = 0; j < m; ++j) {
                auto idx = dists.size() * j / m;
                // Find original point index at this distance
                for (auto pid : cluster) {
                    if (std::abs(distance(points_[pid], center)
                                 - dists[idx]) < 1e-9) {
                        coreset_.push_back(points_[pid]);
                        weights_.push_back(T(cluster.size()) / T(m));
                        break;
                    }
                }
            }
        }
    }

    auto approx_k_center() -> std::vector<Point>;
    auto assign_to_centers(std::vector<Point> const& centers)
        -> std::vector<std::vector<size_t>>;

    size_t k_;
    T eps_;
    std::vector<Point> points_;
    std::vector<Point> coreset_;
    std::vector<T> weights_;
};

} // namespace geom
```

## 48.4 Directional Width Coreset

```cpp
namespace geom {

template <std::floating_point T>
class DirectionalWidthCoreset {
public:
    using Point = NVector<T>;

    DirectionalWidthCoreset(T eps, std::span<const Point> points)
        : eps_{eps}
    {
        points_.assign(points.begin(), points.end());
        build();
    }

    auto const& coreset() const noexcept { return coreset_; }

    // Approximates max_{p,q} (p - q) · u for any direction u
    auto directional_width(NVector<T> const& u) const -> T {
        T min_dot = std::numeric_limits<T>::max();
        T max_dot = std::numeric_limits<T>::lowest();
        for (auto const& p : coreset_) {
            auto d = dot(p, u);
            min_dot = std::min(min_dot, d);
            max_dot = std::max(max_dot, d);
        }
        return max_dot - min_dot;
    }

private:
    void build() {
        // Agarwal–Har-Peled–Varadarajan:
        // ε-coreset for extent = O(1/ε^{(d-1)/2}) points
        // Find extreme points in random directions
        size_t m = static_cast<size_t>(
            std::ceil(std::pow(1.0 / eps_, (d_ - 1.0) / 2.0)));

        std::mt19937 rng{std::random_device{}()};
        std::uniform_real_distribution<T> angle{0, 2 * std::numbers::pi_v<T>};

        for (size_t i = 0; i < m; ++i) {
            // Generate random direction on sphere
            NVector<T> dir(d_);
            // ... (random unit vector generation)
            // Add extremal point in direction dir
            auto extreme = std::ranges::max_element(points_, {},
                [&](Point const& p) { return dot(p, dir); });
            coreset_.push_back(*extreme);
        }
    }

    T eps_;
    size_t d_{2};
    std::vector<Point> points_;
    std::vector<Point> coreset_;
};

} // namespace geom
```

## 48.5 Stream Approximation: Count-Min Sketch

```cpp
namespace geom {

class CountMinSketch {
public:
    CountMinSketch(double eps, double delta)
        : width_{static_cast<size_t>(std::ceil(std::exp(1) / eps))}
        , depth_{static_cast<size_t>(std::ceil(std::log(1.0 / delta)))}
        , counters_(depth_, std::vector<size_t>(width_))
    {
        std::mt19937_64 rng{std::random_device{}()};
        for (auto& row : hashes_) {
            for (auto& h : row) {
                h = rng();
            }
        }
    }

    void update(uint64_t key, int64_t delta = 1) {
        for (size_t d = 0; d < depth_; ++d) {
            auto idx = hash(d, key);
            counters_[d][idx] += delta;
        }
    }

    auto estimate(uint64_t key) const -> int64_t {
        int64_t min_val = std::numeric_limits<int64_t>::max();
        for (size_t d = 0; d < depth_; ++d) {
            auto idx = hash(d, key);
            min_val = std::min(min_val,
                               static_cast<int64_t>(counters_[d][idx]));
        }
        return min_val;
    }

private:
    size_t hash(size_t d, uint64_t key) const {
        return (hashes_[d][0] * key + hashes_[d][1]) % width_;
    }

    size_t width_, depth_;
    std::vector<std::vector<size_t>> counters_;
    std::array<std::array<uint64_t, 2>, 4> hashes_{};
};

} // namespace geom
```

## 48.6 $\ell_2$ Sketch (AMS / Johnson–Lindenstrauss)

```cpp
namespace geom {

class L2Sketch {
public:
    using Vector = std::vector<double>;

    L2Sketch(size_t sketch_size = 128) : m_{sketch_size} {
        std::mt19937_64 rng{42};
        std::normal_distribution<double> normal{0, 1};
        for (auto& row : proj_) {
            for (auto& v : row) v = normal(rng);
        }
    }

    void accumulate(Vector const& v) {
        for (size_t i = 0; i < m_; ++i) {
            for (size_t j = 0; j < v.size(); ++j) {
                sketch_[i] += proj_[i][j] * v[j];
            }
        }
    }

    auto norm_estimate() const -> double {
        double sum = 0;
        for (auto s : sketch_) sum += s * s;
        return std::sqrt(sum / m_);
    }

    auto dot_estimate(L2Sketch const& other) const -> double {
        double sum = 0;
        for (size_t i = 0; i < m_; ++i) {
            sum += sketch_[i] * other.sketch_[i];
        }
        return sum / m_;
    }

private:
    size_t m_;
    std::vector<std::vector<double>> proj_;
    std::vector<double> sketch_{};
};

} // namespace geom
```

## 48.7 References

1. Agarwal, P.K., Har-Peled, S., Varadarajan, K.R.: Geometric approximation via coresets. In: Combinatorial and Computational Geometry, MSRI Pub. 52, pp. 1–30 (2005).
2. Bădoiu, M., Har-Peled, S., Indyk, P.: Approximate clustering via coresets. In: Proc. 34th STOC, pp. 250–257 (2002).
3. Har-Peled, S., Mazumdar, S.: On coresets for $k$-means and $k$-median clustering. In: Proc. 36th STOC, pp. 291–300 (2004).
4. Cormode, G., Muthukrishnan, S.: An improved data stream summary: The count-min sketch and its applications. J. Algorithms 55(1), 58–75 (2005).
5. Alon, N., Matias, Y., Szegedy, M.: The space complexity of approximating the frequency moments. J. Comput. Syst. Sci. 58(1), 137–147 (1999).
6. Driemel, A., Har-Peled, S., Wenk, C.: Approximating the Fréchet distance for realistic curves in near linear time. Discrete Comput. Geom. 48(1), 94–127 (2012).
7. Woodruff, D.P.: Sketching as a tool for numerical linear algebra. Found. Trends Theor. Comput. Sci. 10(1–2), 1–157 (2014).
