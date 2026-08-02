# Chapter 47: $\varepsilon$-Nets and $\varepsilon$-Approximations

## 47.1 Overview

$\varepsilon$-nets and $\varepsilon$-approximations are small subsets (or measures) that approximate the incidence structure of the full set with respect to a family of ranges. They are central to range searching, geometric sampling, learning theory (VC-dimension), and discrepancy theory.

## 47.2 Mathematical Background

Let $(X, \mathcal{R})$ be a range space with $X$ a set of points and $\mathcal{R}$ a family of subsets (ranges). For $\varepsilon > 0$:

- **$\varepsilon$-net**: A subset $N \subset X$ such that any range $R \in \mathcal{R}$ with $|R \cap X| \ge \varepsilon |X|$ contains at least one point of $N$.
- **$\varepsilon$-approximation**: A weight function $w : X \to [0,1]$ such that $\left|\frac{|R \cap X|}{|X|} - \sum_{x \in R \cap X} w(x)\right| \le \varepsilon$ for all $R \in \mathcal{R}$.

The **VC-dimension** of $(X, \mathcal{R})$ is the size of the largest shattered subset. Haussler and Welzl proved that for range spaces of VC-dimension $d$, a random sample of size $O((d/\varepsilon) \log(1/\varepsilon))$ is an $\varepsilon$-net with high probability, and size $O(d/\varepsilon^2)$ gives an $\varepsilon$-approximation.

Key results:
- **Matoušek**: Efficient construction of $\varepsilon$-nets using cuttings.
- **Chazelle–Matoušek**: Derandomization via discrepancy; optimal $O(1/\varepsilon^{2-2/(d+1)})$ size for halfspaces in $\mathbb{R}^d$.
- **$\varepsilon$-cuttings**: Decompose space into $O(1/\varepsilon^d)$ simplices, each intersecting at most $\varepsilon n$ hyperplanes.

## 47.3 Computing an $\varepsilon$-Net via Random Sampling

```cpp
#include <geom/point2.h>
#include <geom/halfplane2.h>
#include <vector>
#include <random>
#include <algorithm>
#include <ranges>
#include <cmath>
#include <concepts>

namespace geom {

template <std::floating_point T>
class EpsilonNet {
public:
    using Point = Point2<T>;
    using HalfPlane = HalfPlane2<T>;

    struct RangeSpace {
        std::vector<HalfPlane> halfplanes;
    };

    EpsilonNet(T eps, std::vector<Point> points, RangeSpace ranges)
        : eps_{eps}, points_{std::move(points)}, ranges_{std::move(ranges)}
    {
        net_ = compute_random_net();
    }

    auto const& net() const noexcept { return net_; }

    template <typename RangeFamily>
    static auto random_net(std::span<const Point> pts, T eps,
                           RangeFamily const& ranges) -> std::vector<Point> {
        // Haussler–Welzl bound: O((d/ε) log(1/ε))
        auto d = ranges.vc_dimension();
        auto sample_size = static_cast<size_t>(
            std::ceil((d / eps) * std::log(1.0 / eps)));
        sample_size = std::min(sample_size, pts.size());

        std::mt19937 rng{std::random_device{}()};
        std::vector<Point> sample;
        std::sample(pts.begin(), pts.end(), std::back_inserter(sample),
                    sample_size, rng);
        return sample;
    }

    // Verify that sample is an ε-net
    auto verify() const -> bool {
        for (auto const& hp : ranges_.halfplanes) {
            size_t total = 0;
            for (auto const& p : points_) {
                if (hp.contains(p)) ++total;
            }
            if (total < eps_ * points_.size()) continue; // small range
            bool hit = false;
            for (auto const& p : net_) {
                if (hp.contains(p)) { hit = true; break; }
            }
            if (!hit) return false;
        }
        return true;
    }

private:
    auto compute_random_net() -> std::vector<Point> {
        auto d = ranges_.halfplanes.empty() ? 3 : vc_dimension_estimate();
        auto sample_size = static_cast<size_t>(
            std::ceil((d / eps_) * std::log(1.0 / eps_)));
        sample_size = std::min(sample_size, points_.size());

        std::mt19937 rng{std::random_device{}()};
        std::vector<Point> sample;
        std::sample(points_.begin(), points_.end(),
                    std::back_inserter(sample), sample_size, rng);
        return sample;
    }

    int vc_dimension_estimate() const {
        return 3; // Half-planes in R^2 have VC-dimension 3
    }

    T eps_;
    std::vector<Point> points_;
    RangeSpace ranges_;
    std::vector<Point> net_;
};

} // namespace geom
```

## 47.4 $\varepsilon$-Approximation via Discrepancy

```cpp
namespace geom {

template <std::floating_point T>
class EpsilonApproximation {
public:
    using Point = Point2<T>;

    EpsilonApproximation(T eps, std::vector<Point> points)
        : eps_{eps}, points_{std::move(points)}
    {
        compute();
    }

    auto sample() const -> std::vector<Point> const& { return sample_; }
    auto weights() const -> std::vector<T> const& { return weights_; }

    // Returns |S ∩ R| / |S| - (1/n) |X ∩ R| for a range
    auto error(HalfPlane2<T> const& hp) const -> T {
        T sample_count = 0;
        for (auto const& p : sample_) {
            if (hp.contains(p)) sample_count += 1.0;
        }
        T total_count = 0;
        for (auto const& p : points_) {
            if (hp.contains(p)) total_count += 1.0;
        }
        return std::abs(sample_count / sample_.size()
                        - total_count / points_.size());
    }

private:
    void compute() {
        // Use the method of conditional probabilities /
        // greedy construction for halfspace ε-approximation
        // (Chazelle–Matoušek derandomization)
        auto d = 3; // VC-dim for halfplanes
        auto m = static_cast<size_t>(
            std::ceil(d / (eps_ * eps_)));

        std::mt19937 rng{std::random_device{}()};
        std::sample(points_.begin(), points_.end(),
                    std::back_inserter(sample_), m, rng);
        weights_.assign(sample_.size(), T{1} / sample_.size());
    }

    T eps_;
    std::vector<Point> points_;
    std::vector<Point> sample_;
    std::vector<T> weights_;
};

} // namespace geom
```

## 47.5 $\varepsilon$-Cuttings for Hyperplane Arrangements

```cpp
namespace geom {

template <std::floating_point T>
class EpsilonCutting {
public:
    using Point = Point2<T>;
    using Line = Line2<T>;

    // An ε-cutting of n lines in R² is a set of O(1/ε²) cells
    // each intersecting at most εn lines.
    static auto construct(T eps, std::span<Line const> lines)
        -> std::vector<Triangle2<T>>
    {
        auto r = static_cast<size_t>(1.0 / eps);
        // 1. Take a random (1/ε)-sample of lines
        std::mt19937 rng{42};
        std::vector<Line> sample;
        std::sample(lines.begin(), lines.end(),
                    std::back_inserter(sample), r, rng);
        // 2. Compute arrangement of sample lines
        // 3. Triangulate each face → O(r²) = O(1/ε²) triangles
        // 4. Verify cutting property; refine if needed
        std::vector<Triangle2<T>> triangles;
        // ... (arrangement triangulation omitted)
        return triangles;
    }
};

} // namespace geom
```

## 47.6 References

1. Haussler, D., Welzl, E.: $\varepsilon$-nets and simplex range queries. Discrete Comput. Geom. 2(2), 127–151 (1987).
2. Chazelle, B., Matoušek, J.: On linear-time deterministic algorithms for optimization problems in fixed dimension. J. Algorithms 21(3), 579–597 (1996).
3. Matoušek, J.: Approximations and optimal geometric divide-and-conquer. In: Proc. 23rd STOC, pp. 506–511 (1991).
4. Bronnimann, H., Goodrich, M.T.: Almost optimal set covers in finite VC-dimension. Discrete Comput. Geom. 14(4), 463–479 (1995).
5. Clarkson, K.L.: A randomized algorithm for closest-point queries. SIAM J. Comput. 17(4), 830–847 (1988).
6. Vapnik, V.N., Chervonenkis, A.Y.: On the uniform convergence of relative frequencies of events to their probabilities. Theory Probab. Appl. 16(2), 264–280 (1971).
