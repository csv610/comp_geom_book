# Chapter 56: Splines and Modeling

## 56.1 Introduction

Splines are piecewise polynomial curves and surfaces used extensively in computer-aided geometric design (CAGD). Bézier curves, B-splines, and NURBS are the standard representations for free-form curves and surfaces in modeling and CAD.

## 56.2 Bézier Curves

A Bézier curve of degree $n$ is defined by $n+1$ control points $P_0,\dots,P_n$:

\[
B(t) = \sum_{i=0}^{n} \binom{n}{i} t^i (1-t)^{n-i} P_i, \quad t \in [0,1]
\]

**de Casteljau's algorithm** evaluates Bézier curves by repeated linear interpolation.

## 56.3 B-Splines

A B-spline of degree $p$ with knot vector $t_0 \le t_1 \le \dots \le t_m$ is:

\[
S(t) = \sum_{i=0}^{n} N_{i,p}(t) P_i
\]

where $N_{i,p}$ are the Cox–de Boor basis functions.

## 56.4 NURBS

Non-Uniform Rational B-Splines extend B-splines with homogeneous weights:

\[
S(t) = \frac{\sum_{i=0}^{n} N_{i,p}(t) w_i P_i}{\sum_{i=0}^{n} N_{i,p}(t) w_i}
\]

## 56.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <vector>
#include <array>
#include <print>
#include <cmath>
#include <ranges>

namespace geom {

// de Casteljau evaluation
template <std::floating_point T>
point<T, 2> bezier_eval(
    std::span<const point<T, 2>> control,
    T t
) {
    int n = static_cast<int>(control.size());
    if (n == 0) return {};
    if (n == 1) return control[0];

    std::vector<point<T, 2>> pts(control.begin(), control.end());
    for (int k = 1; k < n; ++k) {
        for (int i = 0; i < n - k; ++i) {
            pts[i] = pts[i] * (T{1} - t) + pts[i + 1] * t;
        }
    }
    return pts[0];
}

// Bézier subdivision: split curve at t into two curves
template <std::floating_point T>
auto bezier_split(
    std::span<const point<T, 2>> control,
    T t
) -> std::pair<std::vector<point<T, 2>>, std::vector<point<T, 2>>> {
    int n = static_cast<int>(control.size());
    std::vector<std::vector<point<T, 2>>> levels(n);
    levels[0].assign(control.begin(), control.end());

    for (int k = 1; k < n; ++k) {
        for (int i = 0; i < n - k; ++i) {
            levels[k].push_back(
                levels[k-1][i] * (T{1} - t) + levels[k-1][i+1] * t
            );
        }
    }

    std::vector<point<T, 2>> left, right;
    for (int k = 0; k < n; ++k) {
        left.push_back(levels[k][0]);
        right.push_back(levels[n-1-k][k]);
    }
    return {left, right};
}

// B-spline basis functions (Cox–de Boor)
template <std::floating_point T>
T bspline_basis(int i, int p, T t, std::span<const T> knots) {
    if (p == 0) {
        return (t >= knots[i] - T{1e-15} && t < knots[i + 1] - T{1e-15}) ? T{1} : T{0};
    }

    T left  = (knots[i + p] - knots[i] > T{1e-15})
        ? (t - knots[i]) / (knots[i + p] - knots[i])
        : T{0};
    T right = (knots[i + p + 1] - knots[i + 1] > T{1e-15})
        ? (knots[i + p + 1] - t) / (knots[i + p + 1] - knots[i + 1])
        : T{0};

    return left * bspline_basis(i, p - 1, t, knots)
         + right * bspline_basis(i + 1, p - 1, t, knots);
}

template <std::floating_point T>
point<T, 2> bspline_eval(
    std::span<const point<T, 2>> control,
    std::span<const T> knots,
    int p,
    T t
) {
    point<T, 2> result{};
    int n = static_cast<int>(control.size());

    for (int i = 0; i < n; ++i) {
        T basis = bspline_basis(i, p, t, knots);
        result += control[i] * basis;
    }
    return result;
}

// Uniform cubic B-spline evaluation (simplified)
template <std::floating_point T>
point<T, 2> cubic_bspline_segment(
    const point<T, 2>& p0, const point<T, 2>& p1,
    const point<T, 2>& p2, const point<T, 2>& p3,
    T t
) {
    T t2 = t * t;
    T t3 = t2 * t;

    return {
        (T{-1} * p0 + T{3} * p1 - T{3} * p2 + p3) * t3
      + (T{3} * p0 - T{6} * p1 + T{3} * p2) * t2
      + (T{-3} * p0 + T{3} * p2) * t
      + (p0 + T{4} * p1 + p2) * (T{1} / T{6})
    };
}

// NURBS evaluation
template <std::floating_point T>
struct nurbs_curve {
    std::vector<point<T, 2>> control;
    std::vector<T> weights;
    std::vector<T> knots;
    int degree;
};

template <std::floating_point T>
point<T, 2> nurbs_eval(const nurbs_curve<T>& curve, T t) {
    int n = static_cast<int>(curve.control.size());
    point<T, 2> numerator{};
    T denominator = T{0};

    for (int i = 0; i < n; ++i) {
        T basis = bspline_basis(i, curve.degree, t, curve.knots);
        T w = curve.weights[i];
        numerator += curve.control[i] * (basis * w);
        denominator += basis * w;
    }

    if (std::abs(denominator) < T{1e-15}) return {};
    return numerator / denominator;
}

// Catmull–Rom spline (interpolating)
template <std::floating_point T>
point<T, 2> catmull_rom_eval(
    const point<T, 2>& p0, const point<T, 2>& p1,
    const point<T, 2>& p2, const point<T, 2>& p3,
    T t, T alpha = T{0.5}
) {
    // Chordal parameterization
    auto tj = [](const auto& a, const auto& b, T a_param) {
        return std::pow(distance(a, b), a_param);
    };

    T t0 = T{0};
    T t1 = t0 + tj(p0, p1, alpha);
    T t2 = t1 + tj(p1, p2, alpha);
    T t3 = t2 + tj(p2, p3, alpha);

    // Hermite basis
    auto hermite = [](T t, T t0, T t1) -> std::array<T, 4> {
        T h = t1 - t0;
        T s = (t - t0) / h;
        T s2 = s * s, s3 = s2 * s;
        return {
            T{2} * s3 - T{3} * s2 + T{1},           // h00
            -T{2} * s3 + T{3} * s2,                  // h01
            (s3 - T{2} * s2 + s) * h,                // h10
            (s3 - s2) * h                             // h11
        };
    };

    // Compute tangents at p1, p2
    auto m1 = (p2 - p0) * (T{1} / (t2 - t0));
    auto m2 = (p3 - p1) * (T{1} / (t3 - t1));

    auto h = hermite(t, t1, t2);
    return p1 * h[0] + p2 * h[1] + m1 * h[2] + m2 * h[3];
}

} // namespace geom
```

## 56.6 Applications

- **CAD/CAM**: surface modeling for manufacturing
- **Computer animation**: smooth interpolation of motion curves
- **Font design**: TrueType and PostScript outlines
- **Geographic information systems**: contour interpolation

## References

1. Piegl, L., Tiller, W. *The NURBS Book*. 2nd ed., Springer, 1997.
2. Farin, G. *Curves and Surfaces for CAGD*. 5th ed., Morgan Kaufmann, 2002.
3. de Boor, C. *A Practical Guide to Splines*. Springer, 1978.
4. Catmull, E., Rom, R. A class of local interpolating splines. In *Computer Aided Geometric Design*, Academic Press, 1974.
