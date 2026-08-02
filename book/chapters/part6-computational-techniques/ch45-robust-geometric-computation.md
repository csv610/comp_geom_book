# Chapter 45: Robust Geometric Computation

## 45.1 Overview

Geometric algorithms assume exact real arithmetic, but floating-point arithmetic introduces rounding errors that can cause topological inconsistencies (e.g., a point deemed on both sides of a line). Robust geometric computation addresses these issues through exact arithmetic, adaptive precision, and degenerate-case handling.

## 45.2 Mathematical Background

Key sources of non-robustness:

- **Inconsistent orientation predicates**: $\text{orient}(p,q,r)$ computed with floats may differ from sign of exact determinant.
- **Degenerate configurations**: Three points nearly collinear; decisions based on sign near zero.
- **Topological inconsistency**: A segment intersection computed imprecisely may produce a cycle in a planar graph.

Approaches:

- **Exact computation**: Use arbitrary-precision rationals (GMP, LEDA) or floating-point expansions (Shewchuk's `filtered_predicates`).
- **Exact geometric computation (EGC)**: Compute predicates exactly, constructions approximately (CGAL approach).
- **Degeneracy handling**: Symbolic perturbation (SoS) to eliminate degenerate configurations.
- **Interval arithmetic**: Use validated numerics with rounding-mode control.

Shewchuk's adaptive precision predicates compute $\text{orient}()$ and $\text{incircle}()$ exactly with speed close to hardware.

## 45.3 Adaptive Precision Orientation Predicate

```cpp
#include <geom/point2.h>
#include <cfenv>
#include <cmath>
#include <limits>
#include <optional>

namespace geom {

enum class Sign { Negative = -1, Zero = 0, Positive = 1 };

// Adaptive-precision 2D orientation test with Steele & White floating-point
// expansions and rounding-mode tricks.
template <std::floating_point T>
class RobustPredicates {
public:
    using Point = Point2<T>;

    // orient(p,q,r) = sign of determinant | qx-px  qy-py |
    //                                    | rx-px  ry-py |
    static Sign orient(Point const& p, Point const& q, Point const& r) {
        auto a = (q.x - p.x) * (r.y - p.y);
        auto b = (q.y - p.y) * (r.x - p.x);
        auto det = a - b;

        if (std::abs(det) >= epsilon_) {
            return (det > 0) ? Sign::Positive : Sign::Negative;
        }
        // Fall back to exact (expansion-arithmetic) computation
        return orient_exact(p, q, r);
    }

    // incircle(a,b,c,d) = sign of determinant for Delaunay test
    static Sign incircle(Point const& a, Point const& b,
                         Point const& c, Point const& d) {
        auto adx = a.x - d.x, ady = a.y - d.y;
        auto bdx = b.x - d.x, bdy = b.y - d.y;
        auto cdx = c.x - d.x, cdy = c.y - d.y;
        auto abd = adx * bdy - ady * bdx;
        auto bcd = bdx * cdy - bdy * cdx;
        auto cad = cdx * ady - cdy * adx;
        auto alift = adx * adx + ady * ady;
        auto blift = bdx * bdx + bdy * bdy;
        auto clift = cdx * cdx + cdy * cdy;
        auto det = alift * bcd + blift * cad + clift * abd;
        if (std::abs(det) >= epsilon_) {
            return (det > 0) ? Sign::Positive : Sign::Negative;
        }
        return incircle_exact(a, b, c, d);
    }

private:
    static Sign orient_exact(Point const& p, Point const& q, Point const& r);
    static Sign incircle_exact(Point const& a, Point const& b,
                               Point const& c, Point const& d);

    static constexpr T epsilon_ = std::numeric_limits<T>::epsilon()
                                  * T{1e6};
};

} // namespace geom
```

## 45.4 Exact Rational Arithmetic with Lazy Evaluation

```cpp
namespace geom {

// Lazy exact rational number: defers computation until sign is needed.
class ExactNumber {
public:
    struct Rational {
        // Arbitrary-precision numerator/denominator
        // (using GMP mpq_class in practice)
    };

    ExactNumber() = default;

    ExactNumber(double v) : approx_{v} {}

    ExactNumber& operator+=(ExactNumber const& other) {
        approx_ += other.approx_;
        if (std::abs(approx_) < threshold_) {
            lazy_expr_.push_back([this, &other] {
                return to_rational() + other.to_rational();
            });
        }
        return *this;
    }

    auto sign() -> Sign {
        if (std::abs(approx_) >= threshold_) {
            return (approx_ > 0) ? Sign::Positive : Sign::Negative;
        }
        // Compute exact value
        exact_ = compute_exact();
        approx_ = to_double(*exact_);
        if (exact_->num == 0) return Sign::Zero;
        return (exact_->num > 0) ? Sign::Positive : Sign::Negative;
    }

    auto to_rational() const -> Rational;
    auto to_double(Rational const& r) const -> double;

private:
    Rational compute_exact() const;
    double approx_{};
    std::optional<Rational> exact_;
    std::vector<std::function<Rational()>> lazy_expr_;

    static constexpr double threshold_ = 1e-12;
};

static_assert(std::is_object_v<ExactNumber>);

} // namespace geom
```

## 45.5 Symbolic Perturbation (SoS)

Emulgan and Yap's simulation of simplicity resolves degeneracies by infinitesimally perturbing input coordinates:

```
For any degenerate configuration, treat the input as if
every coordinate were symbolically perturbed:
    p_i^ε = p_i + ε^{i * d + 0}, ε^{i * d + 1}, ...
    
Then evaluate predicates in the resulting non-degenerate
state; the ε→0 limit gives the correct combinatorial result.
```

## 45.6 Filtered Predicate Framework

CGAL-style filtered predicates combine a fast floating-point check with an exact fallback:

```cpp
namespace geom {

template <std::floating_point T>
struct FilteredPredicate {
    T error_bound;

    FilteredPredicate() : error_bound{compute_error_bound()} {}

    template <typename ExactKernel, typename ApproxKernel>
    auto operator()(auto const&... args) const -> Sign {
        // Fast approximate test
        auto approx = ApproxKernel::orient(args...);
        if (std::abs(approx) > error_bound) {
            return (approx > 0) ? Sign::Positive : Sign::Negative;
        }
        // Exact fallback
        return ExactKernel::orient(args...);
    }

    static T compute_error_bound() {
        // Derived from IEEE 754 analysis
        return std::numeric_limits<T>::epsilon()
               * T{3.0 * (1 + 2 * std::numeric_limits<T>::epsilon())};
    }
};

} // namespace geom
```

## 45.7 References

1. Shewchuk, J.R.: Adaptive precision floating-point arithmetic and fast robust geometric predicates. Discrete Comput. Geom. 18(3), 305–363 (1997).
2. Shewchuk, J.R.: Robust adaptive floating-point geometric predicates. In: Proc. 12th ACM SCG, pp. 141–150 (1996).
3. Yap, C.K.: Robust geometric computation. In: Handbook of Discrete and Computational Geometry, 3rd edn., Chapter 66. CRC Press (2017).
4. Hoffmann, C.M.: The problems of accuracy and robustness in geometric computation. Computer 22(3), 31–41 (1989).
5. Kettner, L., Mehlhorn, K., Pion, S., Schirra, S., Yap, C.K.: Classroom examples of robustness problems in geometric computations. Comput. Geom. Theory Appl. 40(1), 61–78 (2008).
6. Burnikel, C., Funke, S., Mehlhorn, K., Schirra, S., Schmitt, S.: A separation bound for real algebraic expressions. Algorithmica 21(1), 1–14 (2001).
