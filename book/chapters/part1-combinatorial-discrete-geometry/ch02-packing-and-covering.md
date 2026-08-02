# Chapter 2: Packing and Covering

## 2.1 Introduction

Packing and covering problems ask how many congruent copies of a geometric shape can be placed without overlap, or how few are needed to cover a region. The **packing density** of a shape $K$ is the supremum of the fraction of space occupied by non-overlapping translates of $K$. The **covering density** is the infimum fraction covered by translates whose union contains the region.

## 2.2 Sphere Packing

The Kepler conjecture (proved by Hales) states that the densest packing of equal spheres in $\mathbb{R}^3$ is achieved by the face-centered cubic (FCC) lattice with density $\pi/\sqrt{18} \approx 0.74048$.

For a lattice $\Lambda \subset \mathbb{R}^d$, the packing density of spheres of radius $r$ is:

\[
\Delta(\Lambda) = \frac{\operatorname{vol}(B^d(r))}{\det(\Lambda)}
\]

where $\operatorname{vol}(B^d(r))$ is the volume of a $d$-ball.

### 2.2.1 Lattice Packings

A **lattice packing** is a packing whose centers form a lattice. The most important lattices include:
- $A_d$: the $d$-dimensional checkerboard lattice
- $D_d$: the $d$-dimensional face-centered cubic analog
- $E_8$: the exceptional 8-dimensional lattice
- $\Lambda_{24}$: the Leech lattice

## 2.3 Covering Problems

The **covering radius** of a lattice $\Lambda$ is the smallest $R$ such that closed balls of radius $R$ centered at $\Lambda$ cover $\mathbb{R}^d$.

## 2.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/lattice>
#include <geom/sphere>
#include <concepts>
#include <vector>
#include <optional>
#include <ranges>
#include <random>
#include <print>

namespace geom {

// A lattice represented by a basis matrix
template <std::floating_point T, int D>
class lattice {
    matrix<T, D, D> basis_;
public:
    constexpr lattice(const matrix<T, D, D>& b) : basis_(b) {}

    constexpr point<T, D> operator*(const point<int, D>& v) const {
        point<T, D> result{};
        for (int j = 0; j < D; ++j)
            for (int i = 0; i < D; ++i)
                result[i] += static_cast<T>(v[j]) * basis_[i][j];
        return result;
    }

    T determinant() const { return std::abs(::geom::determinant(basis_)); }
};

// Sphere packing density for a given lattice
template <std::floating_point T, int D>
T packing_density(const lattice<T, D>& L, T radius) {
    T ball_vol = volume_of_ball<T, D>(radius);
    return ball_vol / L.determinant();
}

// Simple greedy sphere packing in a bounded domain
template <std::floating_point T, int D>
std::vector<point<T, D>> greedy_pack(
    const box<T, D>& domain, T radius, int max_spheres)
{
    std::vector<point<T, D>> centers;
    std::mt19937 rng{42};
    std::uniform_real_distribution<T> dist(T{0}, T{1});

    for (int attempt = 0; attempt < max_spheres * 100; ++attempt) {
        point<T, D> p;
        for (int i = 0; i < D; ++i)
            p[i] = domain.min[i] + dist(rng) * (domain.max[i] - domain.min[i]);

        bool valid = std::ranges::all_of(centers, [&](const auto& c) {
            return distance(p, c) >= T{2} * radius - T{1e-9};
        });

        if (valid) {
            centers.push_back(p);
            if (centers.size() >= static_cast<size_t>(max_spheres))
                break;
        }
    }
    return centers;
}

// Check if a set of spheres covers a point
template <std::floating_point T, int D>
bool is_covered(const point<T, D>& p,
                std::span<const point<T, D>> centers, T radius) {
    return std::ranges::any_of(centers, [&](const auto& c) {
        return distance(p, c) <= radius;
    });
}

// Estimate covering density via Monte Carlo
template <std::floating_point T, int D>
T estimate_covering_density(std::span<const point<T, D>> centers,
                            T radius, const box<T, D>& domain, int samples) {
    std::mt19937 rng{42};
    int covered_count = 0;
    for (int i = 0; i < samples; ++i) {
        point<T, D> p;
        for (int j = 0; j < D; ++j)
            p[j] = domain.min[j] + std::generate_canonical<T, 32>(rng) *
                   (domain.max[j] - domain.min[j]);
        if (is_covered(p, centers, radius))
            ++covered_count;
    }
    return static_cast<T>(covered_count) / static_cast<T>(samples);
}

} // namespace geom
```

## 2.5 Applications

- **Error-correcting codes** via sphere packings in Hamming space
- **Sensor network coverage** — covering domains with communication disks
- **Material science** — atomistic packing in crystals and amorphous solids
- **Quantization** — lattice vector quantization for signal compression

## References

1. Conway, J. H., Sloane, N. J. A. *Sphere Packings, Lattices and Groups*. 3rd ed., Springer, 1999.
2. Hales, T. C. "A proof of the Kepler conjecture." *Annals of Mathematics* 162.3 (2005): 1065–1185.
3. Rogers, C. A. *Packing and Covering*. Cambridge University Press, 1964.
4. Zong, C. *Sphere Packings*. Springer, 1999.
