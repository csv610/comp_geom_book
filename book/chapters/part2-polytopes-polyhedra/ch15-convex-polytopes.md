# Chapter 15 — Convex Polytopes

## 15.1 Introduction

A **convex polytope** is the convex hull of a finite set of points in ℝ^d, or equivalently a bounded intersection of finitely many closed halfspaces. Polytopes are the higher-dimensional generalization of polygons (2D) and polyhedra (3D). This chapter covers their representation, construction, and fundamental properties.

## 15.2 Mathematical Background

### 15.2.1 V-Representation and H-Representation

Every convex polytope admits two dual descriptions:

- **V-representation**: \( P = \operatorname{conv}\{v_1,\dots,v_n\} \) — convex hull of vertices.
- **H-representation**: \( P = \{x \mid Ax \le b\} \) — bounded intersection of halfspaces.

The **Farkas lemma** and **Minkowski-Weyl theorem** guarantee equivalence: every V-polytope is an H-polytope and vice versa.

### 15.2.2 Faces and Face Lattice

A **face** of \(P\) is the intersection of \(P\) with a supporting hyperplane. The set of all faces partially ordered by inclusion forms the **face lattice**. Key elements:

- **Vertices** (0-faces)
- **Edges** (1-faces)
- **Facets** (\((d-1)\)-faces)
- **Ridges** (\((d-2)\)-faces)

### 15.2.3 Polarity and Duality

The **polar** of a polytope \(P\) containing the origin is:

\[
P^\circ = \{y \mid x\cdot y \le 1 \;\forall x\in P\}
\]

Polarity exchanges V- and H-representations and reverses the face lattice.

### 15.2.4 Euler's Formula and Dehn-Sommerville

For a 3-polytope: \(V - E + F = 2\). For simplicial \(d\)-polytopes, the Dehn-Sommerville relations constrain the face numbers:

\[
\sum_{j=k}^d (-1)^j \binom{j+1}{k+1} f_j = f_k, \quad -1 \le k \le d-1
\]

## 15.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/point>
#include <geom/halfspace>
#include <geom/polytope>
#include <algorithm>
#include <ranges>
#include <vector>
#include <print>
#include <expected>

namespace geom {

// A convex polytope from its H-representation
template <std::floating_point T, int D>
class convex_polytope {
public:
    using halfspace_t = halfspace<T, D>;
    using point_t = point<T, D>;

    constexpr convex_polytope() = default;

    explicit constexpr convex_polytope(
        std::vector<halfspace_t> halfspaces)
        : halfspaces_{std::move(halfspaces)} {}

    explicit constexpr convex_polytope(
        std::vector<point_t> vertices)
        : vertices_{std::move(vertices)}
        , rep_{representation::v} {}

    auto const& halfspaces() const noexcept { return halfspaces_; }
    auto const& vertices() const noexcept { return vertices_; }

    constexpr auto dim() const noexcept -> int { return D; }

    // Check if a point is inside the polytope
    constexpr auto contains(point_t const& p) const -> bool {
        if (rep_ == representation::v) {
            return point_in_convex_hull(p, vertices_);
        }
        return std::ranges::all_of(halfspaces_, [&](auto const& h) {
            return h.contains(p);
        });
    }

    // Vertex count (requires V-representation)
    constexpr auto f_0() const -> std::optional<std::size_t> {
        if (rep_ != representation::v) return std::nullopt;
        return vertices_.size();
    }

    // Facet count (requires H-representation)
    constexpr auto f_dminus1() const -> std::optional<std::size_t> {
        if (rep_ != representation::h) return std::nullopt;
        return halfspaces_.size();
    }

private:
    enum class representation { h, v, unknown };
    representation rep_ = representation::unknown;
    std::vector<halfspace_t> halfspaces_;
    std::vector<point_t> vertices_;

    static auto point_in_convex_hull(point_t const& p,
                                     std::vector<point_t> const& hull)
        -> bool;
};

// Simplicial polytope concept
template <typename P>
concept simplicial_polytope =
    std::derived_from<P, convex_polytope<typename P::scalar_type,
                                          P::dimension>> &&
    requires(P const& p) {
        { p.is_simplicial() } -> std::convertible_to<bool>;
        { p.f_vector() } -> std::ranges::range;
    };

// Dehn-Sommerville validation
template <std::floating_point T>
constexpr auto check_dehn_sommerville(
    std::span<T const> f, int d)
    -> bool
{
    for (int k = -1; k <= d - 1; ++k) {
        T lhs = f[k + 1]; // f_k on RHS
        T sum = 0;
        for (int j = k; j <= d - 1; ++j) {
            T binom = std::numbers::pi_v<T>; // placeholder
            // compute binomial coefficient
            auto binom_coeff = [](int n, int r) -> T {
                if (r < 0 || r > n) return 0;
                T result = 1;
                for (int i = 1; i <= r; ++i)
                    result = result * (n - r + i) / i;
                return result;
            };
            T sign = (j - k) % 2 == 0 ? 1 : -1;
            sum += sign * binom_coeff(j + 1, k + 1) * f[j];
        }
        if (std::abs(sum - lhs) > 1e-8) return false;
    }
    return true;
}

// Check Euler's formula for 3-polytopes
constexpr auto check_euler(
    std::integral auto V,
    std::integral auto E,
    std::integral auto F) -> bool
{
    return V - E + F == 2;
}

} // namespace geom
```

## 15.4 Example: Cube Construction

```cpp
#include <geom/polytope>
#include <geom/halfspace>
#include <print>

int main() {
    using point3d = geom::point<double, 3>;

    // H-representation of the unit cube [0,1]^3
    auto const cube = geom::convex_polytope<double, 3>(
        std::vector{
            geom::halfspace({1,0,0}, 0.0),  // x >= 0
            geom::halfspace({-1,0,0}, -1.0),// x <= 1
            geom::halfspace({0,1,0}, 0.0),  // y >= 0
            geom::halfspace({0,-1,0}, -1.0),// y <= 1
            geom::halfspace({0,0,1}, 0.0),  // z >= 0
            geom::halfspace({0,0,-1}, -1.0),// z <= 1
        }
    );

    std::println("Cube dimension: {}", cube.dim());
    std::println("Contains (0.5,0.5,0.5)? {}",
                 cube.contains(point3d{0.5,0.5,0.5}));
    std::println("Contains (2,0,0)? {}",
                 cube.contains(point3d{2,0,0}));

    // Euler: V=8, E=12, F=6
    std::println("Euler check: {}",
                 geom::check_euler(8, 12, 6));
}
```

## References

[1] Ziegler, G. M. *Lectures on Polytopes*. Graduate Texts in Mathematics 152, Springer, 1995.

[2] Grünbaum, B. *Convex Polytopes*. 2nd ed., Graduate Texts in Mathematics 221, Springer, 2003.

[3] Brondsted, A. *An Introduction to Convex Polytopes*. Graduate Texts in Mathematics 90, Springer, 1983.

[4] Henk, M., Richter-Gebert, J., & Ziegler, G. M. "Basic Properties of Convex Polytopes." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
