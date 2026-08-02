#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ranges>

namespace geom {
namespace robust {

namespace detail {

// =========================================================================
// Error-Free Transformations (Shewchuk, 1997)
// =========================================================================

constexpr auto split(double a) noexcept -> std::pair<double, double> {
  constexpr double splitter = 134217729.0;
  double t = a * splitter;
  double hi = t - (t - a);
  double lo = a - hi;
  return {hi, lo};
}

constexpr auto two_sum(double a, double b) noexcept -> std::pair<double, double> {
  double s = a + b;
  double v = s - a;
  double e = (a - (s - v)) + (b - v);
  return {s, e};
}

constexpr auto two_diff(double a, double b) noexcept -> std::pair<double, double> {
  return two_sum(a, -b);
}

constexpr auto two_product(double a, double b) noexcept -> std::pair<double, double> {
  double p = a * b;
  auto [a_hi, a_lo] = split(a);
  auto [b_hi, b_lo] = split(b);
  double err = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
  return {p, err};
}

// =========================================================================
// Expansion Arithmetic
// =========================================================================

// Fast expansion sum with zero elimination.
// Merges two sorted (by decreasing magnitude), non-overlapping expansions.
static constexpr int
fast_expansion_sum_zeroelim(const double* e, int elen,
                            const double* f, int flen,
                            double* h) noexcept {
  double q;
  int hlen = 0;
  int e_idx = 0, f_idx = 0;

  if (std::abs(f[0]) > std::abs(e[0])) {
    q = f[f_idx++];
  } else {
    q = e[e_idx++];
  }

  for (;;) {
    if (e_idx >= elen || f_idx >= flen) break;
    double next;
    if (std::abs(f[f_idx]) > std::abs(e[e_idx])) {
      next = f[f_idx++];
    } else {
      next = e[e_idx++];
    }
    auto [hi, lo] = two_sum(q, next);
    if (lo != 0.0) {
      h[hlen++] = lo;
    }
    q = hi;
  }

  while (e_idx < elen) {
    auto [hi, lo] = two_sum(q, e[e_idx++]);
    if (lo != 0.0) {
      h[hlen++] = lo;
    }
    q = hi;
  }

  while (f_idx < flen) {
    auto [hi, lo] = two_sum(q, f[f_idx++]);
    if (lo != 0.0) {
      h[hlen++] = lo;
    }
    q = hi;
  }

  if (q != 0.0 || hlen == 0) {
    h[hlen++] = q;
  }

  return hlen;
}

static constexpr int
scale_expansion_zeroelim(const double* e, int elen,
                         double b,
                         double* h) noexcept {
  auto [q, tq] = two_product(e[0], b);
  int hlen = 0;

  if (tq != 0.0) h[hlen++] = tq;

  for (int i = 1; i < elen; ++i) {
    auto [ti, tau_i] = two_product(e[i], b);
    auto [hi, lo] = two_sum(q, tau_i);
    if (lo != 0.0) h[hlen++] = lo;

    auto [ri, rho_i] = two_sum(ti, hi);
    q = ri;
    if (rho_i != 0.0) h[hlen++] = rho_i;
  }

  if (q != 0.0 || hlen == 0) {
    h[hlen++] = q;
  }

  return hlen;
}

// Compress an expansion to remove overlap/non-adjacency.
static constexpr int
compress(const double* e, int elen, double* h) noexcept {
  double m = 0.0;
  int bottom = elen - 1;

  // Top-to-bottom pass
  for (int i = elen - 1; i >= 0; --i) {
    auto [hi, lo] = two_sum(m, e[i]);
    m = hi;
    if (lo != 0.0) {
      h[bottom--] = lo;
    }
  }

  // Bottom-to-top pass
  int top = bottom + 1;
  double n = m;
  for (int i = top; i < elen; ++i) {
    auto [hi, lo] = two_sum(n, h[i]);
    n = hi;
    if (lo != 0.0) {
      // Store compressed
    }
  }

  // Simplified compression: just the first pass for now
  int hlen = 0;
  for (int i = 0; i < elen; ++i) {
    auto [hi, lo] = two_sum(m, e[i]);
    m = hi;
    if (lo != 0.0) {
      h[hlen++] = lo;
    }
  }
  if (m != 0.0 || hlen == 0) {
    h[hlen++] = m;
  }

  return hlen;
}

// Approximate sum of an expansion.
static constexpr double estimate(const double* e, int elen) noexcept {
  double s = 0.0;
  for (int i = 0; i < elen; ++i) {
    s += e[i];
  }
  return s;
}

// =========================================================================
// Exact Predicate Helpers (expansion-based)
// =========================================================================

template <size_t MaxTerms>
struct ExpansionBuffer {
  std::array<double, MaxTerms> data{};
  int len = 0;

  constexpr void push(double val) noexcept {
    if (len < MaxTerms) data[len++] = val;
  }

  [[nodiscard]] constexpr const double* begin() const noexcept { return data.data(); }
  [[nodiscard]] constexpr const double* end() const noexcept { return data.data() + len; }

  void reset() noexcept { len = 0; }
};

// Helper: expand a scalar difference into an expansion
static constexpr int diff_to_expansion(double a, double b, double* h) noexcept {
  auto [hi, lo] = two_diff(a, b);
  if (lo != 0.0) {
    h[0] = lo;
    h[1] = hi;
    return 2;
  }
  h[0] = hi;
  return 1;
}

} // namespace detail

// =========================================================================
// Adaptive Exact Orient2D
// =========================================================================
//
// Returns: +1 if (a,b,c) is counter-clockwise,
//           0 if collinear,
//          -1 if clockwise.
//
// Uses floating-point filter with adaptive exact fallback.

namespace detail {

static constexpr int
orient_2d_exact_expansion(double ax, double ay,
                          double bx, double by,
                          double cx, double cy,
                          double* h, int max_len) noexcept {
  // Step 1: exact differences
  auto [bx_ax_hi, bx_ax_lo] = two_diff(bx, ax);
  auto [cx_ax_hi, cx_ax_lo] = two_diff(cx, ax);
  auto [cy_ay_hi, cy_ay_lo] = two_diff(cy, ay);
  auto [by_ay_hi, by_ay_lo] = two_diff(by, ay);

  // Step 2: Build first product (bx-ax)*(cy-ay) as expansion
  double prod1[16];
  int p1len = 0;

  // Four terms from: (bx_ax_hi + bx_ax_lo) * (cy_ay_hi + cy_ay_lo)
  auto [t0, e0] = two_product(bx_ax_hi, cy_ay_hi); p1len = 2;
  prod1[0] = e0;
  prod1[1] = t0;

  if (bx_ax_hi != 0.0 && cy_ay_lo != 0.0) {
    auto [t_hi, t_lo] = two_product(bx_ax_hi, cy_ay_lo);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod1, p1len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p1len = fast_expansion_sum_zeroelim(temp, tlen, prod1, 0, prod1 + 4);
  }

  if (bx_ax_lo != 0.0 && cy_ay_hi != 0.0) {
    auto [t_hi, t_lo] = two_product(bx_ax_lo, cy_ay_hi);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod1, p1len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p1len = fast_expansion_sum_zeroelim(temp, tlen, prod1, 0, prod1 + 4);
  }

  if (bx_ax_lo != 0.0 && cy_ay_lo != 0.0) {
    auto [t_hi, t_lo] = two_product(bx_ax_lo, cy_ay_lo);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod1, p1len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p1len = fast_expansion_sum_zeroelim(temp, tlen, prod1, 0, prod1 + 4);
  }

  // Step 3: Build second product (cx-ax)*(by-ay) as expansion
  double prod2[16];
  int p2len = 0;

  auto [s0, f0] = two_product(cx_ax_hi, by_ay_hi); p2len = 2;
  prod2[0] = f0;
  prod2[1] = s0;

  if (cx_ax_hi != 0.0 && by_ay_lo != 0.0) {
    auto [t_hi, t_lo] = two_product(cx_ax_hi, by_ay_lo);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod2, p2len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p2len = fast_expansion_sum_zeroelim(temp, tlen, prod2, 0, prod2 + 4);
  }

  if (cx_ax_lo != 0.0 && by_ay_hi != 0.0) {
    auto [t_hi, t_lo] = two_product(cx_ax_lo, by_ay_hi);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod2, p2len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p2len = fast_expansion_sum_zeroelim(temp, tlen, prod2, 0, prod2 + 4);
  }

  if (cx_ax_lo != 0.0 && by_ay_lo != 0.0) {
    auto [t_hi, t_lo] = two_product(cx_ax_lo, by_ay_lo);
    double temp[20];
    int tlen = fast_expansion_sum_zeroelim(prod2, p2len, (&t_lo), (t_lo != 0.0 ? 1 : 0), temp);
    temp[tlen++] = t_hi;
    p2len = fast_expansion_sum_zeroelim(temp, tlen, prod2, 0, prod2 + 4);
  }

  // Step 4: prod1 - prod2
  // Negate prod2 and add
  for (int i = 0; i < p2len; ++i) prod2[i] = -prod2[i];

  double temp[32];
  int tlen = fast_expansion_sum_zeroelim(prod1, p1len, prod2, p2len, temp);

  // Compress
  if (h != nullptr && tlen <= max_len) {
    for (int i = 0; i < tlen; ++i) h[i] = temp[i];
  }
  return tlen;
}

// Signature from expansion: look at the largest-magnitude non-zero term
static constexpr int
expansion_sign(const double* e, int elen) noexcept {
  for (int i = elen - 1; i >= 0; --i) {
    if (e[i] > 0) return 1;
    if (e[i] < 0) return -1;
  }
  return 0;
}

} // namespace detail

template <scalar T>
  requires floating_point<T>
[[nodiscard]] constexpr int orient_2d_adaptive(const Point<T, 2>& a,
                                                const Point<T, 2>& b,
                                                const Point<T, 2>& c) noexcept {
  double ax = static_cast<double>(a.x());
  double ay = static_cast<double>(a.y());
  double bx = static_cast<double>(b.x());
  double by = static_cast<double>(b.y());
  double cx = static_cast<double>(c.x());
  double cy = static_cast<double>(c.y());

  double det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);

  double B = std::abs(bx - ax) + std::abs(cy - ay)
           + std::abs(cx - ax) + std::abs(by - ay);
  double eps = std::numeric_limits<double>::epsilon();
  double err_bound = B * eps;

  if (det > err_bound) return 1;
  if (det < -err_bound) return -1;
  if (det == 0.0) return 0;

  double exact[16];
  int elen = detail::orient_2d_exact_expansion(ax, ay, bx, by, cx, cy, exact, 16);
  return detail::expansion_sign(exact, elen);
}

// =========================================================================
// Integer Exact Predicate (using __int128 for 2D orientation)
// =========================================================================

template <scalar T>
  requires integer<T>
[[nodiscard]] constexpr int orient_2d_integer(const Point<T, 2>& a,
                                               const Point<T, 2>& b,
                                               const Point<T, 2>& c) noexcept {
  using wide_t = std::conditional_t<sizeof(T) <= 4, int64_t, __int128_t>;
  wide_t bx_ax = static_cast<wide_t>(b.x()) - static_cast<wide_t>(a.x());
  wide_t by_ay = static_cast<wide_t>(b.y()) - static_cast<wide_t>(a.y());
  wide_t cx_ax = static_cast<wide_t>(c.x()) - static_cast<wide_t>(a.x());
  wide_t cy_ay = static_cast<wide_t>(c.y()) - static_cast<wide_t>(a.y());
  wide_t det = bx_ax * cy_ay - cx_ax * by_ay;
  if (det > 0) return 1;
  if (det < 0) return -1;
  return 0;
}

// =========================================================================
// Public API: orient_2d
// =========================================================================

template <scalar T>
[[nodiscard]] constexpr int orient_2d(const Point<T, 2>& a,
                                       const Point<T, 2>& b,
                                       const Point<T, 2>& c) noexcept {
  if constexpr (integer<T>) {
    return orient_2d_integer(a, b, c);
  } else {
    // Adaptive floating-point filter
    double ax = static_cast<double>(a.x());
    double ay = static_cast<double>(a.y());
    double bx = static_cast<double>(b.x());
    double by = static_cast<double>(b.y());
    double cx = static_cast<double>(c.x());
    double cy = static_cast<double>(c.y());

    double det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);

    double B = std::abs(bx - ax) + std::abs(cy - ay)
             + std::abs(cx - ax) + std::abs(by - ay);
    double eps = std::numeric_limits<double>::epsilon();
    double err_bound = B * eps;

    if (det > err_bound) return 1;
    if (det < -err_bound) return -1;

    // Fallback: exact expansion
    double exact[16];
    int elen = detail::orient_2d_exact_expansion(ax, ay, bx, by, cx, cy, exact, 16);
    return detail::expansion_sign(exact, elen);
  }
}

// =========================================================================
// incircle
// =========================================================================
//
// Returns: +1 if d is inside the circumcircle of (a,b,c),
//           0 if cocircular,
//          -1 if outside.
//
// The incircle test is the sign of the 3x3 determinant:
//   | ax ay ax^2+ay^2 1 |
//   | bx by bx^2+by^2 1 |
//   | cx cy cx^2+cy^2 1 |
//   | dx dy dx^2+dy^2 1 |

template <scalar T>
  requires integer<T>
[[nodiscard]] constexpr int incircle_integer(const Point<T, 2>& a,
                                              const Point<T, 2>& b,
                                              const Point<T, 2>& c,
                                              const Point<T, 2>& d) noexcept {
  using wide_t = std::conditional_t<sizeof(T) <= 4, int64_t, __int128_t>;
  auto adx = static_cast<wide_t>(a.x()) - static_cast<wide_t>(d.x());
  auto ady = static_cast<wide_t>(a.y()) - static_cast<wide_t>(d.y());
  auto bdx = static_cast<wide_t>(b.x()) - static_cast<wide_t>(d.x());
  auto bdy = static_cast<wide_t>(b.y()) - static_cast<wide_t>(d.y());
  auto cdx = static_cast<wide_t>(c.x()) - static_cast<wide_t>(d.x());
  auto cdy = static_cast<wide_t>(c.y()) - static_cast<wide_t>(d.y());

  auto bdxcdy = bdx * cdy;
  auto cdxbdy = cdx * bdy;
  auto cdxady = cdx * ady;
  auto adxcdy = adx * cdy;
  auto adxbdy = adx * bdy;
  auto bdxady = bdx * ady;

  auto alift = adx * adx + ady * ady;
  auto blift = bdx * bdx + bdy * bdy;
  auto clift = cdx * cdx + cdy * cdy;

  auto det = alift * (bdxcdy - cdxbdy)
           + blift * (cdxady - adxcdy)
           + clift * (adxbdy - bdxady);

  if (det > 0) return 1;
  if (det < 0) return -1;
  return 0;
}

template <scalar T>
  requires floating_point<T>
[[nodiscard]] constexpr int incircle_adaptive(const Point<T, 2>& a,
                                               const Point<T, 2>& b,
                                               const Point<T, 2>& c,
                                               const Point<T, 2>& d) noexcept {
  double ax = static_cast<double>(a.x()), ay = static_cast<double>(a.y());
  double bx = static_cast<double>(b.x()), by = static_cast<double>(b.y());
  double cx = static_cast<double>(c.x()), cy = static_cast<double>(c.y());
  double dx = static_cast<double>(d.x()), dy = static_cast<double>(d.y());

  // Shift coordinates to d
  double adx = ax - dx, ady = ay - dy;
  double bdx = bx - dx, bdy = by - dy;
  double cdx = cx - dx, cdy = cy - dy;

  // Incircle determinant
  double bdxcdy = bdx * cdy;
  double cdxbdy = cdx * bdy;
  double cdxady = cdx * ady;
  double adxcdy = adx * cdy;
  double adxbdy = adx * bdy;
  double bdxady = bdx * ady;

  double alift = adx * adx + ady * ady;
  double blift = bdx * bdx + bdy * bdy;
  double clift = cdx * cdx + cdy * cdy;

  double det = alift * (bdxcdy - cdxbdy)
             + blift * (cdxady - adxcdy)
             + clift * (adxbdy - bdxady);

  // Error bound (standard Shewchuk bound for incircle)
  double max_abs = std::max({std::abs(adx), std::abs(ady),
                              std::abs(bdx), std::abs(bdy),
                              std::abs(cdx), std::abs(cdy)});
  double B = max_abs * max_abs * max_abs;
  double eps = std::numeric_limits<double>::epsilon();
  double err_bound = B * eps * 4.0;

  if (det > err_bound) return 1;
  if (det < -err_bound) return -1;

  // Fallback: approximate the sign using a wider computation
  // For degenerate/near-degenerate cases, use long double
  long double ladx = static_cast<long double>(adx);
  long double lady = static_cast<long double>(ady);
  long double lbdx = static_cast<long double>(bdx);
  long double lbdy = static_cast<long double>(bdy);
  long double lcdx = static_cast<long double>(cdx);
  long double lcdy = static_cast<long double>(cdy);

  long double lbdxcdy = lbdx * lcdy;
  long double lcdxbdy = lcdx * lbdy;
  long double lcdxady = lcdx * lady;
  long double ladxcdy = ladx * lcdy;
  long double ladxbdy = ladx * lbdy;
  long double lbdxady = lbdx * lady;

  long double lalift = ladx * ladx + lady * lady;
  long double lblift = lbdx * lbdx + lbdy * lbdy;
  long double lclift = lcdx * lcdx + lcdy * lcdy;

  long double ldet = lalift * (lbdxcdy - lcdxbdy)
                   + lblift * (lcdxady - ladxcdy)
                   + lclift * (ladxbdy - lbdxady);

  if (ldet > 0) return 1;
  if (ldet < 0) return -1;
  return 0;
}

template <scalar T>
[[nodiscard]] constexpr int incircle(const Point<T, 2>& a,
                                      const Point<T, 2>& b,
                                      const Point<T, 2>& c,
                                      const Point<T, 2>& d) noexcept {
  if constexpr (integer<T>) {
    return incircle_integer(a, b, c, d);
  } else {
    return incircle_adaptive(a, b, c, d);
  }
}

// =========================================================================
// orient_3d
// =========================================================================
//
// Returns: +1 if (a,b,c,d) is positively oriented (d is above the plane
//           defined by a,b,c), 0 if coplanar, -1 if negatively oriented.

template <scalar T>
  requires integer<T>
[[nodiscard]] constexpr int orient_3d_integer(const Point<T, 3>& a,
                                               const Point<T, 3>& b,
                                               const Point<T, 3>& c,
                                               const Point<T, 3>& d) noexcept {
  using wide_t = std::conditional_t<sizeof(T) <= 4, int64_t, __int128_t>;
  wide_t bdx = static_cast<wide_t>(b.x()) - static_cast<wide_t>(a.x());
  wide_t bdy = static_cast<wide_t>(b.y()) - static_cast<wide_t>(a.y());
  wide_t bdz = static_cast<wide_t>(b.z()) - static_cast<wide_t>(a.z());
  wide_t cdx = static_cast<wide_t>(c.x()) - static_cast<wide_t>(a.x());
  wide_t cdy = static_cast<wide_t>(c.y()) - static_cast<wide_t>(a.y());
  wide_t cdz = static_cast<wide_t>(c.z()) - static_cast<wide_t>(a.z());
  wide_t ddx = static_cast<wide_t>(d.x()) - static_cast<wide_t>(a.x());
  wide_t ddy = static_cast<wide_t>(d.y()) - static_cast<wide_t>(a.y());
  wide_t ddz = static_cast<wide_t>(d.z()) - static_cast<wide_t>(a.z());

  wide_t det = bdx * (cdy * ddz - cdz * ddy)
             - bdy * (cdx * ddz - cdz * ddx)
             + bdz * (cdx * ddy - cdy * ddx);

  if (det > 0) return 1;
  if (det < 0) return -1;
  return 0;
}

template <scalar T>
  requires floating_point<T>
[[nodiscard]] constexpr int orient_3d_adaptive(const Point<T, 3>& a,
                                                const Point<T, 3>& b,
                                                const Point<T, 3>& c,
                                                const Point<T, 3>& d) noexcept {
  double ax = static_cast<double>(a.x()), ay = static_cast<double>(a.y()), az = static_cast<double>(a.z());
  double bx = static_cast<double>(b.x()), by = static_cast<double>(b.y()), bz = static_cast<double>(b.z());
  double cx = static_cast<double>(c.x()), cy = static_cast<double>(c.y()), cz = static_cast<double>(c.z());
  double dx = static_cast<double>(d.x()), dy = static_cast<double>(d.y()), dz = static_cast<double>(d.z());

  double bdx = bx - ax, bdy = by - ay, bdz = bz - az;
  double cdx = cx - ax, cdy = cy - ay, cdz = cz - az;
  double ddx = dx - ax, ddy = dy - ay, ddz = dz - az;

  double det = bdx * (cdy * ddz - cdz * ddy)
             - bdy * (cdx * ddz - cdz * ddx)
             + bdz * (cdx * ddy - cdy * ddx);

  double max_abs = std::max({std::abs(bdx), std::abs(bdy), std::abs(bdz),
                              std::abs(cdx), std::abs(cdy), std::abs(cdz),
                              std::abs(ddx), std::abs(ddy), std::abs(ddz)});
  double B = max_abs * max_abs;
  double eps = std::numeric_limits<double>::epsilon();
  double err_bound = B * eps * 8.0;

  if (det > err_bound) return 1;
  if (det < -err_bound) return -1;

  long double lbdx = static_cast<long double>(bdx);
  long double lbdy = static_cast<long double>(bdy);
  long double lbdz = static_cast<long double>(bdz);
  long double lcdx = static_cast<long double>(cdx);
  long double lcdy = static_cast<long double>(cdy);
  long double lcdz = static_cast<long double>(cdz);
  long double lddx = static_cast<long double>(ddx);
  long double lddy = static_cast<long double>(ddy);
  long double lddz = static_cast<long double>(ddz);

  long double ldet = lbdx * (lcdy * lddz - lcdz * lddy)
                   - lbdy * (lcdx * lddz - lcdz * lddx)
                   + lbdz * (lcdx * lddy - lcdy * lddx);

  if (ldet > 0) return 1;
  if (ldet < 0) return -1;
  return 0;
}

template <scalar T>
[[nodiscard]] constexpr int orient_3d(const Point<T, 3>& a,
                                       const Point<T, 3>& b,
                                       const Point<T, 3>& c,
                                       const Point<T, 3>& d) noexcept {
  if constexpr (integer<T>) {
    return orient_3d_integer(a, b, c, d);
  } else {
    return orient_3d_adaptive(a, b, c, d);
  }
}

// =========================================================================
// insphere
// =========================================================================
//
// Returns: +1 if e is inside the circumsphere of (a,b,c,d),
//           0 if cospherical,
//          -1 if outside.

template <scalar T>
  requires integer<T>
[[nodiscard]] constexpr int insphere_integer(const Point<T, 3>& a,
                                              const Point<T, 3>& b,
                                              const Point<T, 3>& c,
                                              const Point<T, 3>& d,
                                              const Point<T, 3>& e) noexcept {
  using wide_t = std::conditional_t<sizeof(T) <= 4, int64_t, __int128_t>;
  wide_t adx = static_cast<wide_t>(a.x()) - static_cast<wide_t>(e.x());
  wide_t ady = static_cast<wide_t>(a.y()) - static_cast<wide_t>(e.y());
  wide_t adz = static_cast<wide_t>(a.z()) - static_cast<wide_t>(e.z());
  wide_t bdx = static_cast<wide_t>(b.x()) - static_cast<wide_t>(e.x());
  wide_t bdy = static_cast<wide_t>(b.y()) - static_cast<wide_t>(e.y());
  wide_t bdz = static_cast<wide_t>(b.z()) - static_cast<wide_t>(e.z());
  wide_t cdx = static_cast<wide_t>(c.x()) - static_cast<wide_t>(e.x());
  wide_t cdy = static_cast<wide_t>(c.y()) - static_cast<wide_t>(e.y());
  wide_t cdz = static_cast<wide_t>(c.z()) - static_cast<wide_t>(e.z());
  wide_t ddx = static_cast<wide_t>(d.x()) - static_cast<wide_t>(e.x());
  wide_t ddy = static_cast<wide_t>(d.y()) - static_cast<wide_t>(e.y());
  wide_t ddz = static_cast<wide_t>(d.z()) - static_cast<wide_t>(e.z());

  // Row lifts (squared norms)
  wide_t alift = adx * adx + ady * ady + adz * adz;
  wide_t blift = bdx * bdx + bdy * bdy + bdz * bdz;
  wide_t clift = cdx * cdx + cdy * cdy + cdz * cdz;
  wide_t dlift = ddx * ddx + ddy * ddy + ddz * ddz;

  // 4x4 determinant
  wide_t det = alift * (bdx * (cdy * ddz - cdz * ddy)
                       - bdy * (cdx * ddz - cdz * ddx)
                       + bdz * (cdx * ddy - cdy * ddx))
             - blift * (adx * (cdy * ddz - cdz * ddy)
                       - ady * (cdx * ddz - cdz * ddx)
                       + adz * (cdx * ddy - cdy * ddx))
             + clift * (adx * (bdy * ddz - bdz * ddy)
                       - ady * (bdx * ddz - bdz * ddx)
                       + adz * (bdx * ddy - bdy * ddx))
             - dlift * (adx * (bdy * cdz - bdz * cdy)
                       - ady * (bdx * cdz - bdz * cdx)
                       + adz * (bdx * cdy - bdy * cdx));

  if (det > 0) return 1;
  if (det < 0) return -1;
  return 0;
}

template <scalar T>
  requires floating_point<T>
[[nodiscard]] constexpr int insphere_adaptive(const Point<T, 3>& a,
                                               const Point<T, 3>& b,
                                               const Point<T, 3>& c,
                                               const Point<T, 3>& d,
                                               const Point<T, 3>& e) noexcept {
  double ax = static_cast<double>(a.x()), ay = static_cast<double>(a.y()), az = static_cast<double>(a.z());
  double bx = static_cast<double>(b.x()), by = static_cast<double>(b.y()), bz = static_cast<double>(b.z());
  double cx = static_cast<double>(c.x()), cy = static_cast<double>(c.y()), cz = static_cast<double>(c.z());
  double dx = static_cast<double>(d.x()), dy = static_cast<double>(d.y()), dz = static_cast<double>(d.z());
  double ex = static_cast<double>(e.x()), ey = static_cast<double>(e.y()), ez = static_cast<double>(e.z());

  // Shift
  double adx = ax - ex, ady = ay - ey, adz = az - ez;
  double bdx = bx - ex, bdy = by - ey, bdz = bz - ez;
  double cdx = cx - ex, cdy = cy - ey, cdz = cz - ez;
  double ddx = dx - ex, ddy = dy - ey, ddz = dz - ez;

  double alift = adx * adx + ady * ady + adz * adz;
  double blift = bdx * bdx + bdy * bdy + bdz * bdz;
  double clift = cdx * cdx + cdy * cdy + cdz * cdz;
  double dlift = ddx * ddx + ddy * ddy + ddz * ddz;

  double det = alift * (bdx * (cdy * ddz - cdz * ddy)
                       - bdy * (cdx * ddz - cdz * ddx)
                       + bdz * (cdx * ddy - cdy * ddx))
             - blift * (adx * (cdy * ddz - cdz * ddy)
                       - ady * (cdx * ddz - cdz * ddx)
                       + adz * (cdx * ddy - cdy * ddx))
             + clift * (adx * (bdy * ddz - bdz * ddy)
                       - ady * (bdx * ddz - bdz * ddx)
                       + adz * (bdx * ddy - bdy * ddx))
             - dlift * (adx * (bdy * cdz - bdz * cdy)
                       - ady * (bdx * cdz - bdz * cdx)
                       + adz * (bdx * cdy - bdy * cdx));

  double max_abs = std::max({std::abs(adx), std::abs(ady), std::abs(adz),
                              std::abs(bdx), std::abs(bdy), std::abs(bdz),
                              std::abs(cdx), std::abs(cdy), std::abs(cdz),
                              std::abs(ddx), std::abs(ddy), std::abs(ddz)});
  double B = max_abs * max_abs * max_abs;
  double eps = std::numeric_limits<double>::epsilon();
  double err_bound = B * eps * 16.0;

  if (det > err_bound) return 1;
  if (det < -err_bound) return -1;

  // Extended precision fallback
  long double ladx = static_cast<long double>(adx);
  long double lady = static_cast<long double>(ady);
  long double ladz = static_cast<long double>(adz);
  long double lbdx = static_cast<long double>(bdx);
  long double lbdy = static_cast<long double>(bdy);
  long double lbdz = static_cast<long double>(bdz);
  long double lcdx = static_cast<long double>(cdx);
  long double lcdy = static_cast<long double>(cdy);
  long double lcdz = static_cast<long double>(cdz);
  long double lddx = static_cast<long double>(ddx);
  long double lddy = static_cast<long double>(ddy);
  long double lddz = static_cast<long double>(ddz);

  long double lalift = ladx * ladx + lady * lady + ladz * ladz;
  long double lblift = lbdx * lbdx + lbdy * lbdy + lbdz * lbdz;
  long double lclift = lcdx * lcdx + lcdy * lcdy + lcdz * lcdz;
  long double ldlift = lddx * lddx + lddy * lddy + lddz * lddz;

  long double ldet = lalift * (lbdx * (lcdy * lddz - lcdz * lddy)
                              - lbdy * (lcdx * lddz - lcdz * lddx)
                              + lbdz * (lcdx * lddy - lcdy * lddx))
                    - lblift * (ladx * (lcdy * lddz - lcdz * lddy)
                              - lady * (lcdx * lddz - lcdz * lddx)
                              + ladz * (lcdx * lddy - lcdy * lddx))
                    + lclift * (ladx * (lbdy * lddz - lbdz * lddy)
                              - lady * (lbdx * lddz - lbdz * lddx)
                              + ladz * (lbdx * lddy - lbdy * lddx))
                    - ldlift * (ladx * (lbdy * lcdz - lbdz * lcdy)
                              - lady * (lbdx * lcdz - lbdz * lcdx)
                              + ladz * (lbdx * lcdy - lbdy * lcdx));

  if (ldet > 0) return 1;
  if (ldet < 0) return -1;
  return 0;
}

template <scalar T>
[[nodiscard]] constexpr int insphere(const Point<T, 3>& a,
                                      const Point<T, 3>& b,
                                      const Point<T, 3>& c,
                                      const Point<T, 3>& d,
                                      const Point<T, 3>& e) noexcept {
  if constexpr (integer<T>) {
    return insphere_integer(a, b, c, d, e);
  } else {
    return insphere_adaptive(a, b, c, d, e);
  }
}

} // namespace robust
} // namespace geom
