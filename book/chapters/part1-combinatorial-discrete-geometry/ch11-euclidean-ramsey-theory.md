# Chapter 11: Euclidean Ramsey Theory

## 11.1 Introduction

Euclidean Ramsey theory asks: for a given finite configuration $K \subset \mathbb{R}^d$, is it true that for any $r$-coloring of $\mathbb{R}^d$, some congruent copy of $K$ is monochromatic? This is the **Euclidean Ramsey problem**. The fundamental theorem by Gallai (and independently by Witt) answers this for certain configurations.

## 11.2 Gallai–Witt Theorem

**Gallai–Witt theorem** (the multidimensional van der Waerden theorem): For any finite set $F \subset \mathbb{Z}^d$ and any $r$-coloring of $\mathbb{Z}^d$, there exists a monochromatic homothetic copy $\lambda F + t$ of $F$.

### 11.2.1 van der Waerden's Theorem

The 1-dimensional case: any $r$-coloring of $\mathbb{N}$ contains arbitrarily long monochromatic arithmetic progressions.

## 11.3 Hadwiger–Debrunner $(p,q)$-Problem

The $(p,q)$-problem sits at the intersection of Ramsey theory and Helly-type theorems: given a family of convex sets in $\mathbb{R}^d$ such that among any $p$ sets, some $q$ intersect, what is the minimal piercing number?

## 11.4 The Happy Ending Problem

The **Erdős–Szekeres theorem** (the "Happy Ending Problem"): any set of $n$ points in general position in the plane contains a convex $k$-gon for $n \ge 2^{k-2} + 1$.

## 11.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polygon>
#include <geom/convex_hull>
#include <concepts>
#include <vector>
#include <map>
#include <set>
#include <ranges>
#include <algorithm>
#include <print>
#include <random>

namespace geom {

// Erdős–Szekeres: find a convex k-gon in a point set (if one exists)
template <std::floating_point T>
std::optional<std::vector<int>> find_convex_k_gon(
    std::span<const point<T, 2>> pts, int k)
{
    int n = static_cast<int>(pts.size());
    // Brute-force search for small n, k (O(n^k) — for illustration only)
    std::vector<int> indices(k);
    auto next_comb = [&]() -> bool {
        for (int i = k - 1; i >= 0; --i) {
            if (indices[i] < n - (k - 1 - i)) {
                ++indices[i];
                for (int j = i + 1; j < k; ++j)
                    indices[j] = indices[j - 1] + 1;
                return true;
            }
        }
        return false;
    };

    std::ranges::iota(indices, 0);
    do {
        std::vector<point<T, 2>> candidate;
        for (int i : indices) candidate.push_back(pts[i]);
        auto hull = convex_hull(candidate);
        if (static_cast<int>(hull.size()) == k)
            return indices;
    } while (next_comb());

    return std::nullopt;
}

// Check if a set of points contains a monochromatic congruent copy of K
// under r-coloring (simplified: only translation, no rotation)
template <std::floating_point T>
bool has_monochromatic_congruent(
    std::span<const point<T, 2>> config,
    std::span<const point<T, 2>> colored_points,
    std::span<const int> colors,
    int r)
{
    // For each translation vector that aligns one point of config to a point
    // in colored_points, check if the whole config maps to points of same color
    int k = static_cast<int>(config.size());
    int n = static_cast<int>(colored_points.size());

    for (int anchor_idx = 0; anchor_idx < n; ++anchor_idx) {
        auto offset = colored_points[anchor_idx] - config[0];
        std::set<int> used_colors;
        bool all_contained = true;

        for (int j = 0; j < k; ++j) {
            point<T, 2> target = config[j] + offset;
            bool found = false;
            for (int p = 0; p < n; ++p) {
                if (distance(colored_points[p], target) < T{1e-9}) {
                    used_colors.insert(colors[p]);
                    found = true;
                    break;
                }
            }
            if (!found) { all_contained = false; break; }
        }

        if (all_contained && used_colors.size() == 1)
            return true;
    }
    return false;
}

// Simulate a Gallai-type coloring to find monochromatic homothetic copies
template <std::floating_point T>
std::vector<point<T, 2>> gallai_witt_simulation(
    const std::vector<point<int, 2>>& pattern,
    int r, int max_n)
{
    std::vector<point<T, 2>> monochromatic;
    std::mt19937 rng{42};
    std::uniform_int_distribution<int> color_dist(0, r - 1);

    // Color Z^2 within a bounding box
    std::map<std::pair<int, int>, int> coloring;
    for (int x = -max_n; x <= max_n; ++x)
        for (int y = -max_n; y <= max_n; ++y)
            coloring[{x, y}] = color_dist(rng);

    // Search for monochromatic homothetic copy
    for (auto& [origin, _] : coloring) {
        auto [ox, oy] = origin;
        int ref_color = coloring[origin];
        // Check scaled patterns
        for (int s = 1; s <= 5; ++s) {
            bool all_same = true;
            for (auto& p : pattern) {
                auto key = std::pair{ox + s * p.x(), oy + s * p.y()};
                if (!coloring.contains(key) || coloring[key] != ref_color) {
                    all_same = false;
                    break;
                }
            }
            if (all_same) {
                monochromatic.clear();
                for (auto& p : pattern)
                    monochromatic.emplace_back(
                        static_cast<T>(ox + s * p.x()),
                        static_cast<T>(oy + s * p.y()));
                return monochromatic;
            }
        }
    }
    return monochromatic;
}

} // namespace geom
```

## 11.6 Applications

- **Combinatorial number theory** — van der Waerden and Szemerédi theorems
- **Discrepancy theory** — coloring problems with geometric constraints
- **Computer graphics** — color quantization and dithering
- **Network coding** — rainbow coloring problems

## References

1. Erdős, P., Szekeres, G. "A combinatorial problem in geometry." *Compositio Math.* 2 (1935): 463–470.
2. Graham, R. L. "Euclidean Ramsey theory." *Handbook of Discrete and Computational Geometry*, CRC Press, 2017.
3. Graham, R. L., Rothschild, B. L., Spencer, J. H. *Ramsey Theory*. 2nd ed., Wiley, 1990.
4. Matoušek, J. *Lectures on Discrete Geometry*. Springer, 2002.
