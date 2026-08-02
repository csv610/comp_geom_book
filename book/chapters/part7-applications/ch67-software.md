# Chapter 67: Geometric Software

## 67.1 Introduction

Geometric software faces unique challenges: numerical robustness, degenerate input handling, and performance at scale. This chapter surveys software design patterns, numerical issues, and validation strategies for computational geometry libraries.

## 67.2 Software Architecture

### 67.2.1 Generic Programming

C++23 concepts enable precise specification of geometric interfaces:

```cpp
template <typename T>
concept GeometricPoint = requires(T p, T q) {
    { p.x() } -> std::convertible_to<double>;
    { p.y() } -> std::convertible_to<double>;
    { p - q } -> std::same_as<T>;
    { dot(p, q) } -> std::floating_point;
};
```

### 67.2.2 Policy-Based Design

Policies for arithmetic, validation, and container selection allow compile-time customization:

```cpp
template <typename T, typename ArithmeticPolicy = exact_arithmetic<T>>
struct point { ... };
```

## 67.3 Numerical Robustness

Geometric predicates must be exact despite floating-point error. The **Shewchuk predicates** use adaptive precision arithmetic for orientation and incircle tests.

### 67.3.1 Exact Predicates, Approximate Construction

The gold standard: predicates use exact arithmetic (via expansion arithmetic or arbitrary precision), while constructions (intersection points) use standard floating point.

### 67.3.2 Degeneracy Handling

Degenerate cases (collinear points, coincident vertices) break naive implementations. Strategies include:

- **Symbolic perturbation**: add infinitesimal noise to break ties consistently
- **Interval arithmetic**: track error bounds to detect uncertain cases
- **Exact rational arithmetic**: use arbitrary-precision rationals

## 67.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/predicates>
#include <concepts>
#include <type_traits>
#include <limits>
#include <print>
#include <span>
#include <ranges>
#include <variant>
#include <cstdint>

namespace geom {

// --- Numerical policies ---

// Exact arithmetic using arbitrary-precision rationals (concept)
template <typename T>
concept ExactNumber = requires(T a, T b) {
    { a + b } -> std::same_as<T>;
    { a * b } -> std::same_as<T>;
    { a / b } -> std::same_as<T>;
    { a == b } -> std::convertible_to<bool>;
    { a < b } -> std::convertible_to<bool>;
};

// Floating-point with interval error tracking
template <std::floating_point T>
struct interval {
    T lo, hi;

    interval(T v) : lo(v), hi(v) {}
    interval(T l, T h) : lo(l), hi(h) {}

    interval operator+(const interval& o) const {
        return {lo + o.lo, hi + o.hi};
    }
    interval operator-(const interval& o) const {
        return {lo - o.hi, hi - o.lo};
    }
    interval operator*(const interval& o) const {
        auto [a, b, c, d] = std::tuple{lo * o.lo, lo * o.hi, hi * o.lo, hi * o.hi};
        return {std::min({a,b,c,d}), std::max({a,b,c,d})};
    }

    T width() const { return hi - lo; }
    bool contains_zero() const { return lo <= T{0} && hi >= T{0}; }
    bool is_certain() const { return !contains_zero(); }
};

// --- Robust predicate: orientation test with adaptive precision ---

enum class sign { NEGATIVE = -1, ZERO = 0, POSITIVE = 1 };

template <std::floating_point T>
sign orientation_adaptive(
    const point<T, 2>& p, const point<T, 2>& q, const point<T, 2>& r
) {
    // Shewchuk-style adaptive precision (simplified)
    T det = (q.x() - p.x()) * (r.y() - p.y()) - (r.x() - p.x()) * (q.y() - p.y());

    if (std::abs(det) > std::numeric_limits<T>::epsilon() * T{1024}) {
        return det > T{0} ? sign::POSITIVE : sign::NEGATIVE;
    }

    // Fallback: exact computation using expansions
    // In practice, use Shewchuk's exactinit() and orient2d()
    return det > T{0} ? sign::POSITIVE :
           det < T{0} ? sign::NEGATIVE : sign::ZERO;
}

// --- Compile-time dispatch for arithmetic policy ---

struct floating_policy {
    template <typename T>
    static T epsilon() { return std::numeric_limits<T>::epsilon(); }
};

struct exact_predicate_policy {
    template <typename T>
    static T epsilon() { return T{0}; }  // always use exact
};

// Policy-based point type
template <typename T, typename Policy = floating_policy>
class policy_point {
    T x_, y_;
public:
    policy_point(T x, T y) : x_(x), y_(y) {}

    T x() const { return x_; }
    T y() const { return y_; }

    // Orientation using the configured policy
    sign orientation(const policy_point& q, const policy_point& r) const {
        T det = (q.x_ - x_) * (r.y_ - y_) - (r.x_ - x_) * (q.y_ - y_);
        T eps = Policy::template epsilon<T>();

        if (std::abs(det) > eps) {
            return det > T{0} ? sign::POSITIVE : sign::NEGATIVE;
        }
        return sign::ZERO;
    }
};

// --- Symbolic perturbation (simulation of simplicity) ---

template <std::floating_point T>
class perturbed_point {
    point<T, 2> p_;
    int index_;

public:
    perturbed_point(const point<T, 2>& p, int idx) : p_(p), index_(idx) {}

    // Orientation with symbolic perturbation
    sign perturbed_orientation(const perturbed_point& q, const perturbed_point& r) const {
        auto base = orientation_adaptive<T>(p_, q.p_, r.p_);
        if (base != sign::ZERO) return base;

        // Break ties by index order (SoS)
        // The perturbation is: p(ε) = p + (ε^0, ε^1, ...)
        // For 2D: consider indices to break collinearity
        if (index_ < q.index_ && index_ < r.index_) return sign::POSITIVE;
        if (index_ > q.index_ && index_ > r.index_) return sign::NEGATIVE;
        // More detailed tie-breaking needed for full correctness
        return sign::ZERO;
    }
};

// --- Validation: self-checking geometric predicate ---

template <std::floating_point T>
struct validated_orientation {
    sign result;
    T    error_bound;
    bool is_certain;
};

template <std::floating_point T>
validated_orientation<T> orient2d_validated(
    const point<T, 2>& p, const point<T, 2>& q, const point<T, 2>& r
) {
    // Using interval arithmetic
    interval<T> ix(p.x()), iy(p.y());
    interval<T> qx(q.x()), qy(q.y());
    interval<T> rx(r.x()), ry(r.y());

    auto det = (qx - ix) * (ry - iy) - (rx - ix) * (qy - iy);

    if (det.lo > T{0}) return {sign::POSITIVE, det.width(), true};
    if (det.hi < T{0}) return {sign::NEGATIVE, det.width(), true};

    // Uncertain — need exact arithmetic
    return {det.lo > T{0} ? sign::POSITIVE : (det.hi < T{0} ? sign::NEGATIVE : sign::ZERO),
            det.width(), false};
}

// --- Geometric kernel concept ---

template <typename K>
concept GeometricKernel = requires {
    typename K::FT;           // field type
    typename K::Point_2;      // 2D point
    typename K::Vector_2;     // 2D vector
    typename K::Segment_2;    // 2D segment
    typename K::Triangle_2;   // 2D triangle
    typename K::Circle_2;     // 2D circle
};

// A minimal kernel implementation
template <std::floating_point T>
struct default_kernel {
    using FT = T;
    using Point_2   = point<T, 2>;
    using Vector_2  = vec<T, 2>;
    using Segment_2 = segment<T, 2>;
    using Triangle_2 = triangle<T, 2>;
    using Circle_2  = circle_2d<T>;
};

// An exact kernel using rational numbers
// (requires arbitrary-precision rational library)
template <typename Rational>
struct exact_kernel {
    using FT = Rational;
    // Points use rational coordinates
    // struct Point_2 { Rational x, y; };
    // All predicates are exact by construction
};

// --- Software testing utilities ---

template <std::floating_point T>
bool test_orientation_consistency(std::span<const point<T, 2>> pts) {
    // For any triple (i,j,k), orientation should be antisymmetric
    int n = static_cast<int>(pts.size());
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            for (int k = j + 1; k < n; ++k) {
                auto s1 = orientation_adaptive(pts[i], pts[j], pts[k]);
                auto s2 = orientation_adaptive(pts[j], pts[i], pts[k]);
                // s1 should be -s2 (or 0 if degenerate)
                if (static_cast<int>(s1) != -static_cast<int>(s2) &&
                    s1 != sign::ZERO && s2 != sign::ZERO)
                    return false;
            }
        }
    }
    return true;
}

// Benchmark timing for predicate evaluation
template <std::floating_point T>
void benchmark_predicates(int n_trials = 1000000) {
    auto pts = random_points<T, 2>(100);
    auto t1 = std::chrono::high_resolution_clock::now();

    int count = 0;
    for (int t = 0; t < n_trials; ++t) {
        int i = t % 97, j = (t + 17) % 97, k = (t + 42) % 97;
        auto s = orientation_adaptive(pts[i], pts[j], pts[k]);
        if (s != sign::ZERO) ++count;
    }

    auto t2 = std::chrono::high_resolution_clock::now();
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t1).count();
    std::println("{} orientations in {} ms ({} M/s)", n_trials, ms, n_trials / ms / 1000.0);
}

} // namespace geom
```

## 67.5 Software Design Patterns for Geometry

| Pattern | Purpose | Example |
|---------|---------|---------|
| **Policy-based design** | Compile-time algorithm customization | Arithmetic, validation, container |
| **CRTP** | Static polymorphism for geometric types | Point base class |
| **Traits** | Type introspection for geometric properties | `point_traits<T>::dimension` |
| **Visitor** | Algorithm dispatch over geometric variants | Arrangement traversal |
| **Curiously recurring template pattern** | Mixin for dimension-independent code | `transformable<Derived>` |

## 67.6 Debugging Geometric Algorithms

- **Visualization**: render intermediate states to SVG or interactively
- **Assertion checking**: verify invariants (e.g., planar graph Euler formula)
- **Random testing**: generate random configurations and verify postconditions
- **Deterministic replay**: seed random number generators for reproducibility

## References

1. Shewchuk, J. R. Adaptive precision floating-point arithmetic and fast robust geometric predicates. *Discrete & Computational Geometry* 18(3):305–363, 1997.
2. Hoffmann, C. M. The problems of accuracy and robustness in geometric computation. *Computer-Aided Design* 21(1):31–41, 1989.
3. Schirra, S. Robustness and precision issues in geometric computation. In *Handbook of Computational Geometry*, 2000.
4. Edelsbrunner, H., Mücke, E. P. Simulation of simplicity: a technique to cope with degenerate cases in geometric algorithms. *ACM Trans. Graphics* 9(1):66–104, 1990.
