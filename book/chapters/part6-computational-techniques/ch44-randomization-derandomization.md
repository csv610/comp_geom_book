# Chapter 44: Randomization and Derandomization

## 44.1 Overview

Randomization simplifies geometric algorithm design by breaking adversarial input orders, enabling expected-case guarantees, and constructing $\varepsilon$-nets and cuttings. Derandomization converts randomized algorithms into deterministic ones while preserving asymptotic efficiency, often using conditional expectations or the method of limited independence.

## 44.2 Mathematical Background

Key techniques:

- **Randomized incremental construction (RIC)**: Insert objects in random order; expected complexity often optimal (e.g., convex hull, Delaunay triangulation, trapezoidal maps).
- **Random sampling**: Clarkson–Shor technique for analyzing expected complexity.
- **Conditional expectations**: Derandomize by greedily fixing random choices.
- **Limited independence**: $\varepsilon$-biased and $k$-wise independent hash families.
- **Method of conditional probabilities**: Construct a deterministic object satisfying a property that a random object satisfies with positive probability.

Clarkson's algorithm for linear programming in $\mathbb{R}^d$ runs in $O(d^2 n + d^{d/2} \log n)$ expected time.

## 44.3 Randomized Incremental Construction of Convex Hull

```cpp
#include <geom/point2.h>
#include <geom/polygon2.h>
#include <vector>
#include <random>
#include <algorithm>
#include <ranges>
#include <list>

namespace geom {

template <std::floating_point T>
class RandomizedConvexHull {
public:
    using Point = Point2<T>;

    explicit RandomizedConvexHull(std::vector<Point> pts)
        : pts_{std::move(pts)}
    {
        std::mt19937 rng{std::random_device{}()};
        std::ranges::shuffle(pts_, rng);
    }

    auto compute() -> Polygon2<T> {
        if (pts_.size() < 3) return {};

        // Start with triangle
        auto hull = Polygon2<T>({pts_[0], pts_[1], pts_[2]});

        for (auto const& p : pts_ | std::views::drop(3)) {
            auto visible_edges = find_visible_edges(hull, p);
            if (visible_edges.empty()) continue; // point inside hull

            auto [first_idx, last_idx] = visible_edges[0];
            auto last_idx_for = [&](auto const& edge_pair) { return edge_pair.second; };

            // Remove visible portion and insert new point
            auto& vertices = hull.vertices();
            auto first_after = last_idx;
            if (first_idx > last_idx) {
                // Wrap around
                vertices.erase(vertices.begin() + first_idx, vertices.end());
                vertices.erase(vertices.begin(), vertices.begin() + last_idx + 1);
            } else {
                vertices.erase(vertices.begin() + first_idx,
                               vertices.begin() + last_idx + 1);
            }
            vertices.insert(vertices.begin() + first_idx, p);
        }
        return hull;
    }

private:
    // Returns pairs (start, end) for visible edge chains
    auto find_visible_edges(Polygon2<T> const& hull, Point const& p) const
        -> std::vector<std::pair<size_t, size_t>>;
    
    std::vector<Point> pts_;
};

} // namespace geom
```

## 44.4 Random Sampling and the Clarkson–Shor Technique

The Clarkson–Shor technique bounds the expected size of conflict lists: for a random sample $R \subset S$ of size $r$, the expected number of objects in $S \setminus R$ that conflict with a face of the arrangement induced by $R$ is $O(n / r)$.

```cpp
namespace geom {

template <std::floating_point T>
class RandomSampleLP {
public:
    using Point = Point2<T>;

    // Clarkson's randomized LP in 2D
    auto solve(std::vector<HalfPlane2<T>> const& hplanes,
               Point const& start) const -> std::optional<Point> {
        auto n = hplanes.size();
        if (n == 0) return start;

        auto R = select_random_sample(hplanes, size_t(std::sqrt(n)));

        // Solve LP on sample recursively
        auto opt = solve(hplanes_from_sample(R), start);
        if (!opt) return std::nullopt;

        // Find violating constraints in full set
        auto violators = find_violating(hplanes, *opt);
        if (violators.empty()) return opt;

        // Add violators and recurse
        return solve(violators, *opt);
    }

private:
    std::vector<HalfPlane2<T>> select_random_sample(
        std::vector<HalfPlane2<T>> const& all, size_t k) const;
    std::vector<HalfPlane2<T>> find_violating(
        std::vector<HalfPlane2<T>> const& hplanes, Point const& p) const;
};

} // namespace geom
```

## 44.5 Derandomization via Conditional Expectations

To derandomize a geometric algorithm that relies on random ordering, one can simulate the random process deterministically by making choices that maximize the conditional expectation of success.

```cpp
namespace geom {

template <std::floating_point T>
struct DeterministicSampler {
    // Produces a sample that matches the expected properties
    // of a random sample using the method of conditional probabilities.
    static auto sample(std::span<Point2<T>> points, size_t k)
        -> std::vector<Point2<T>>
    {
        std::vector<Point2<T>> result;
        // Greedily choose points preserving the conditional expectation
        auto remaining = std::vector(points.begin(), points.end());
        while (result.size() < k && !remaining.empty()) {
            // Pick the point that maximizes/minimizes the conditional expectation
            auto best_it = remaining.begin();
            // (evaluation of conditional expectation omitted)
            result.push_back(*best_it);
            remaining.erase(best_it);
        }
        return result;
    }
};

} // namespace geom
```

## 44.6 References

1. Clarkson, K.L., Shor, P.W.: Applications of random sampling in computational geometry, II. Discrete Comput. Geom. 4(5), 387–421 (1989).
2. Clarkson, K.L.: A randomized algorithm for closest-point queries. SIAM J. Comput. 17(4), 830–847 (1988).
3. Mulmuley, K.: Computational Geometry: An Introduction Through Randomized Algorithms. Prentice Hall (1994).
4. Chazelle, B., Matoušek, J.: On linear-time deterministic algorithms for optimization problems in fixed dimension. J. Algorithms 21(3), 579–597 (1996).
5. Seidel, R.: A simple and fast incremental randomized algorithm for computing trapezoidal decompositions and for triangulating polygons. Comput. Geom. Theory Appl. 1(1), 51–64 (1991).
6. Motwani, R., Raghavan, P.: Randomized Algorithms. Cambridge University Press (1995).
