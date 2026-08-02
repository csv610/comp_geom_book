# Chapter 60: Grassmann–Cayley Algebra

## 60.1 Introduction

Grassmann–Cayley algebra is an algebraic framework for geometric reasoning that generalizes vector algebra to higher-dimensional incidence relationships. It combines the **Grassmann algebra** (exterior algebra) with the **Cayley bracket** notation for expressing projective invariants.

## 60.2 Exterior Algebra

The exterior (Grassmann) algebra $\bigwedge(V)$ over a vector space $V$ is the graded algebra whose product $\wedge$ is associative, bilinear, and alternating:

\[
u \wedge v = -v \wedge u, \quad u \wedge u = 0
\]

### 60.2.1 Blades and Grades

A **$k$-blade** is a product of $k$ vectors. The space $\bigwedge^k V$ of $k$-blades has dimension $\binom{n}{k}$.

## 60.3 The Bracket Algebra

The **bracket** $[a_1, \dots, a_n]$ is the determinant of the $n \times n$ matrix whose rows are coordinates of vectors $a_i$ in $\mathbb{R}^n$:

\[
[a_1, \dots, a_n] = \det[a_1 \; \cdots \; a_n]
\]

Brackets are invariant under $SL(n)$ transformations and satisfy Grassmann–Plücker relations.

## 60.4 Cayley Factorization

The **meet** ($\vee$) and **join** ($\wedge$) operations on linear subspaces are dual. In $\mathbb{R}^3$:

- The join of two points is a line
- The meet of two planes is a line
- The join of a point and a plane is the whole space

## 60.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/vector>
#include <array>
#include <print>
#include <ranges>
#include <cmath>
#include <concepts>

namespace geom {

// Exterior algebra in R^3 — k-vectors
template <std::floating_point T>
struct ext_vector_0 {
    // Scalars (0-vectors)
    T s;
    auto operator<=>(const ext_vector_0&) const = default;
};

template <std::floating_point T>
struct ext_vector_1 {
    // 1-vectors (vectors in R^3)
    T x, y, z;
    auto operator<=>(const ext_vector_1&) const = default;
};

template <std::floating_point T>
struct ext_vector_2 {
    // 2-vectors (bivectors = dual of vectors)
    T yz, zx, xy;  // coefficients of e2∧e3, e3∧e1, e1∧e2
    auto operator<=>(const ext_vector_2&) const = default;
};

template <std::floating_point T>
struct ext_vector_3 {
    // 3-vectors (pseudoscalars)
    T s;
    auto operator<=>(const ext_vector_3&) const = default;
};

// Wedge product: 1-vector ∧ 1-vector → 2-vector
template <std::floating_point T>
ext_vector_2<T> operator^(const ext_vector_1<T>& a, const ext_vector_1<T>& b) {
    return {a.y * b.z - a.z * b.y,   // yz
            a.z * b.x - a.x * b.z,   // zx
            a.x * b.y - a.y * b.x};  // xy
}

// Wedge product: 1-vector ∧ 2-vector → 3-vector
template <std::floating_point T>
ext_vector_3<T> operator^(const ext_vector_1<T>& a, const ext_vector_2<T>& b) {
    return {a.x * b.yz + a.y * b.zx + a.z * b.xy};
}

// Wedge product: 2-vector ∧ 1-vector → 3-vector
template <std::floating_point T>
ext_vector_3<T> operator^(const ext_vector_2<T>& a, const ext_vector_1<T>& b) {
    return {a.yz * b.x + a.zx * b.y + a.xy * b.z};
}

// Hodge star: 1-vector ↔ 2-vector in R^3
template <std::floating_point T>
ext_vector_2<T> hodge_star(const ext_vector_1<T>& v) {
    return {v.x, v.y, v.z};
}

template <std::floating_point T>
ext_vector_1<T> hodge_star(const ext_vector_2<T>& v) {
    return {v.yz, v.zx, v.xy};
}

// Bracket computation in R^d
template <std::floating_point T, int D>
T bracket(std::span<const point<T, D>, D> pts) {
    matrix<T, D, D> m;
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j)
            m[i][j] = pts[i][j];
    return determinant(m);
}

// Bracket of vectors (not points)
template <std::floating_point T, int D>
T bracket_vec(std::span<const vec<T, D>, D> vecs) {
    matrix<T, D, D> m;
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j)
            m[i][j] = vecs[i][j];
    return determinant(m);
}

// Grassmann–Plücker relations in R^3
// For any four vectors a,b,c,d:
// [a,b,c] d - [a,b,d] c + [a,c,d] b - [b,c,d] a = 0
template <std::floating_point T>
vec<T, 3> grassmann_plucker_relation(
    const vec<T, 3>& a, const vec<T, 3>& b,
    const vec<T, 3>& c, const vec<T, 3>& d
) {
    std::array<vec<T, 3>, 3> abc{a, b, c};
    std::array<vec<T, 3>, 3> abd{a, b, d};
    std::array<vec<T, 3>, 3> acd{a, c, d};
    std::array<vec<T, 3>, 3> bcd{b, c, d};

    T abc_b = bracket_vec<T, 3>(abc);
    T abd_b = bracket_vec<T, 3>(abd);
    T acd_b = bracket_vec<T, 3>(acd);
    T bcd_b = bracket_vec<T, 3>(bcd);

    // [a,b,c] d - [a,b,d] c + [a,c,d] b - [b,c,d] a = 0
    return (d * abc_b) - (c * abd_b) + (b * acd_b) - (a * bcd_b);
}

// Plücker coordinates for a line through points p, q in R^3
template <std::floating_point T>
struct plucker_line {
    // Direction vector (q - p)
    // Moment vector: p × q
    vec<T, 3> direction;
    vec<T, 3> moment;

    // Plücker relation: direction · moment = 0
    bool is_valid() const {
        return std::abs(dot(direction, moment)) < T{1e-12};
    }
};

template <std::floating_point T>
plucker_line<T> plucker_from_points(const point<T, 3>& p, const point<T, 3>& q) {
    vec<T, 3> d = q - p;
    vec<T, 3> m = cross(p, q);
    return {d, m};
}

// Meet of two lines in R^3 (if they intersect)
template <std::floating_point T>
std::optional<point<T, 3>> meet_lines(
    const plucker_line<T>& l1,
    const plucker_line<T>& l2
) {
    // The meet point satisfies: x = l1.moment × l2.moment - (l1.direction × l2.moment + l2.direction × l1.moment) * t
    // Simplified: solve l1.direction × p + l1.moment = 0, l2.direction × p + l2.moment = 0
    vec<T, 3> n = cross(l1.direction, l2.direction);
    if (length(n) < T{1e-15}) return std::nullopt;  // parallel

    // Point of closest approach
    T t = dot(cross(l2.direction, l1.moment) + cross(l1.moment, l2.direction), n) /
          dot(n, n);
    return point<T, 3>{l1.moment + cross(l1.direction, vec<T, 3>{t, t, t})};
}

// Regressive product (meet) via the duality of exterior algebra
// The meet A ∨ B is the dual of the join of the duals
template <std::floating_point T>
ext_vector_1<T> meet(const ext_vector_2<T>& a, const ext_vector_2<T>& b) {
    // In R^3, the meet of two bivectors (planes) is a 1-vector (line direction)
    return {
        a.yz * b.xy - a.xy * b.yz - a.zx * b.xy + a.xy * b.zx,  // x
        a.zx * b.xy - a.xy * b.zx + a.xy * b.yz - a.yz * b.xy,  // y
        a.xy * b.yz - a.yz * b.xy + a.yz * b.zx - a.zx * b.yz   // z
    };
}

// Cayley factorization: determine if a bracket expression is realizable
// as point coordinates (simplified)
template <std::floating_point T, int D>
bool is_realizable(std::span<const T, D> bracket_values) {
    // Check Grassmann–Plücker relations among all (d+2)-tuples
    // For realizable chirotopes, all GP relations hold
    // Placeholder: return true
    return true;
}

// Determinantal formula for the circumcircle of three points in R^2
template <std::floating_point T>
point<T, 2> circumcenter_via_bracket(
    const point<T, 2>& a,
    const point<T, 2>& b,
    const point<T, 2>& c
) {
    // Using Cayley-Menger-like determinant formulas
    // |a|^2 * (b - c) + |b|^2 * (c - a) + |c|^2 * (a - b)
    // divided by 2 * (a × b + b × c + c × a)
    // where × is the 2D cross product

    T a2 = dot(a, a), b2 = dot(b, b), c2 = dot(c, c);
    T denom = T{2} * (cross(a, b) + cross(b, c) + cross(c, a));

    if (std::abs(denom) < T{1e-15}) return {};

    T ux = (a2 * (b.y() - c.y()) + b2 * (c.y() - a.y()) + c2 * (a.y() - b.y())) / denom;
    T uy = (a2 * (c.x() - b.x()) + b2 * (a.x() - c.x()) + c2 * (b.x() - a.x())) / denom;

    return {ux, uy};
}

// Evaluate bracket expression using C++23 static_assert for dimension checking
template <std::floating_point T, int D>
constexpr int required_points = D;

} // namespace geom
```

## 60.6 Applications

- **Computer vision**: projective reconstruction from multiple views
- **Robotics**: screw theory and Lie algebra for kinematics
- **Structural biology**: conformation spaces of molecules
- **Automated theorem proving**: geometric reasoning with brackets

## References

1. Barnabei, M., Brini, A., Rota, G.-C. On the exterior calculus of invariant theory. *J. Algebra* 96(1):120–160, 1985.
2. Sturmfels, B. *Algorithms in Invariant Theory*. Springer, 1993.
3. White, N. L. A non-commutative algorithm for multiplying Grassmann–Cayley numbers. *SIAM J. Computing* 14(1):106–121, 1985.
4. Hestenes, D., Sobczyk, G. *Clifford Algebra to Geometric Calculus*. Reidel, 1984.
