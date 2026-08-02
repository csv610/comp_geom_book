#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <geom/core/concepts.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <vector>

namespace geom {

template <scalar T>
class SturmSequence {
public:
  explicit SturmSequence(const std::vector<T>& coeffs)
      : coeffs_(coeffs) {
    while (!coeffs_.empty() && approx_zero(coeffs_.back(), epsilon<T>))
      coeffs_.pop_back();
    if (coeffs_.empty()) coeffs_ = {T{0}};
    build_sequence();
  }

  [[nodiscard]] T evaluate(const std::vector<T>& poly, T x) const {
    T result = T{0};
    for (T c : poly)
      result = result * x + c;
    return result;
  }

  [[nodiscard]] size_t sign_changes(T x) const {
    size_t changes = 0;
    std::optional<bool> prev_sign;

    for (const auto& poly : seq_) {
      T val = evaluate(poly, x);
      if (approx_zero(val, epsilon<T>)) continue;
      bool cur_sign = val > T{0};
      if (prev_sign.has_value() && *prev_sign != cur_sign)
        ++changes;
      prev_sign = cur_sign;
    }

    return changes;
  }

  [[nodiscard]] size_t num_real_roots(const BBox<T, 1>& interval) const {
    if (seq_.empty()) return 0;
    T a = interval.min()[0], b = interval.max()[0];
    if (a > b) std::swap(a, b);

    size_t changes_a = sign_changes(a);
    size_t changes_b = sign_changes(b);

    if (changes_a < changes_b)
      return changes_b - changes_a;
    return changes_a - changes_b;
  }

  [[nodiscard]] std::vector<BBox<T, 1>> isolate_real_roots() const {
    std::vector<BBox<T, 1>> roots;
    if (seq_.size() < 2) return roots;

    auto count_total = num_real_roots(BBox<T, 1>{Point<T, 1>{T{-100}},
                                                  Point<T, 1>{T{100}}});
    if (count_total == 0) return roots;

    std::vector<BBox<T, 1>> stack;
    stack.emplace_back(Point<T, 1>{T{-100}}, Point<T, 1>{T{100}});

    while (!stack.empty()) {
      auto iv = stack.back();
      stack.pop_back();

      auto n = num_real_roots(iv);
      if (n == 0) continue;
      if (n == 1) {
        roots.push_back(iv);
        continue;
      }

      T mid = (iv.min()[0] + iv.max()[0]) / T{2};
      stack.emplace_back(Point<T, 1>{mid}, Point<T, 1>{iv.max()[0]});
      stack.emplace_back(Point<T, 1>{iv.min()[0]}, Point<T, 1>{mid});
    }

    std::ranges::sort(roots, [](const auto& a, const auto& b) {
      return a.min()[0] < b.min()[0];
    });

    return roots;
  }

private:
  std::vector<T> coeffs_;
  std::vector<std::vector<T>> seq_;

  void build_sequence() {
    seq_.clear();
    if (coeffs_.size() == 1 && approx_zero(coeffs_[0], epsilon<T>)) {
      seq_.push_back({T{0}});
      return;
    }

    seq_.push_back(coeffs_);
    seq_.push_back(derivative(coeffs_));

    while (true) {
      auto& last = seq_.back();
      if (last.size() == 1 && approx_zero(last[0], epsilon<T>)) {
        seq_.pop_back();
        break;
      }
      auto prev = seq_[seq_.size() - 2];
      auto rem = polynomial_rem(prev, last);
      if (rem.size() == 1 && approx_zero(rem[0], epsilon<T>))
        break;
      seq_.push_back(rem);
    }
  }

  [[nodiscard]] std::vector<T> derivative(const std::vector<T>& poly) const {
    if (poly.size() <= 1) return {T{0}};
    std::vector<T> deriv(poly.size() - 1);
    size_t deg = poly.size() - 1;
    for (size_t i = 0; i < deriv.size(); ++i)
      deriv[i] = poly[i] * static_cast<T>(deg - i);
    return deriv;
  }

  [[nodiscard]] std::vector<T> polynomial_rem(
      const std::vector<T>& a, const std::vector<T>& b) const {
    auto p = a;
    auto q = b;
    while (!p.empty() && approx_zero(p[0], epsilon<T>))
      p.erase(p.begin());
    while (!q.empty() && approx_zero(q[0], epsilon<T>))
      q.erase(q.begin());

    if (q.empty()) return {T{0}};
    if (p.size() < q.size()) return p;

    T lead_q = q[0];
    size_t deg_diff = p.size() - q.size();

    for (size_t k = 0; k <= deg_diff; ++k) {
      T factor = p[0] / lead_q;
      for (size_t j = 0; j < q.size(); ++j)
        p[j] -= factor * q[j];
      p.erase(p.begin());
    }

    while (!p.empty() && approx_zero(p[0], epsilon<T>))
      p.erase(p.begin());

    return p.empty() ? std::vector<T>{T{0}} : p;
  }
};

struct IntervalRoot {
  template <std::invocable<double> F>
  [[nodiscard]] static std::optional<double> bisect_find_root(
      F f, double a, double b, double tol) {
    double fa = f(a);
    double fb = f(b);

    if (fa * fb > 0) return std::nullopt;

    if (std::abs(fa) < tol) return a;
    if (std::abs(fb) < tol) return b;

    for (size_t iter = 0; iter < 200; ++iter) {
      double mid = (a + b) / 2;
      double fmid = f(mid);

      if (std::abs(fmid) < tol || (b - a) / 2 < tol)
        return mid;

      if (fa * fmid < 0) {
        b = mid;
        fb = fmid;
      } else {
        a = mid;
        fa = fmid;
      }
    }

    return (a + b) / 2;
  }

  template <std::invocable<double> F, std::invocable<double> DF>
  [[nodiscard]] static std::optional<double> newton_find_root(
      F f, DF df, double x0, double tol, size_t max_iters) {
    double x = x0;

    for (size_t iter = 0; iter < max_iters; ++iter) {
      double fx = f(x);
      if (std::abs(fx) < tol) return x;

      double dfx = df(x);
      if (std::abs(dfx) < std::numeric_limits<double>::min())
        return std::nullopt;

      double dx = fx / dfx;
      x = x - dx;

      if (std::abs(dx) < tol) return x;
    }

    return std::abs(f(x)) < tol ? std::optional<double>{x} : std::nullopt;
  }
};

template <scalar T>
[[nodiscard]] std::vector<std::vector<T>> resultant(
    const std::vector<T>& coeffs_p, const std::vector<T>& coeffs_q) {
  auto trim = [](std::vector<T> c) {
    while (!c.empty() && approx_zero(c.back(), epsilon<T>))
      c.pop_back();
    return c;
  };

  auto p = trim(coeffs_p);
  auto q = trim(coeffs_q);

  size_t m = p.empty() ? 0 : p.size() - 1;
  size_t n = q.empty() ? 0 : q.size() - 1;

  if (m == 0 || n == 0) return {};

  size_t sz = m + n;
  std::vector<std::vector<T>> mat(sz, std::vector<T>(sz, T{0}));

  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j <= m; ++j)
      if (i + j < sz && p.size() > j)
        mat[i][i + j] = p[j];

  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j <= n; ++j)
      if (i + j < sz && q.size() > j)
        mat[n + i][i + j] = q[j];

  return mat;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> cylindrical_algebraic_decomposition_2d(
    const std::vector<std::vector<T>>& polys) {

  std::vector<T> critical_x;
  for (const auto& coeffs : polys) {
    if (coeffs.empty()) continue;
    SturmSequence<T> sturm(coeffs);
    for (auto& iv : sturm.isolate_real_roots()) {
      critical_x.push_back((iv.min()[0] + iv.max()[0]) / T{2});
    }

    auto deriv = coeffs;
    for (size_t i = 0; i + 1 < deriv.size(); ++i)
      deriv[i] = deriv[i] * static_cast<T>(deriv.size() - 1 - i);
    if (deriv.size() > 1) {
      deriv.pop_back();
      SturmSequence<T> sturm_d(deriv);
      for (auto& iv : sturm_d.isolate_real_roots()) {
        critical_x.push_back((iv.min()[0] + iv.max()[0]) / T{2});
      }
    }
  }

  if (critical_x.empty()) critical_x = {T{0}};

  std::ranges::sort(critical_x);
  auto [fe, le] = std::ranges::unique(
      critical_x, [](T a, T b) { return approx_equal(a, b, epsilon<T>); });
  critical_x.erase(fe, le);

  if (critical_x.empty()) critical_x = {T{0}};

  std::vector<Point<T, 2>> samples;

  auto sample_between = [&](T x_left, T x_right) {
    if (x_left > x_right) std::swap(x_left, x_right);
    T x_mid = (x_left + x_right) / T{2};

    std::vector<T> y_vals;
    for (const auto& coeffs : polys) {
      T y = T{0};
      for (size_t i = 0; i < coeffs.size(); ++i) {
        T term = coeffs[i];
        for (size_t p = 0; p < coeffs.size() - 1 - i; ++p)
          term *= x_mid;
        y += term;
      }
      if (!approx_zero(y, epsilon<T>) && std::isfinite(static_cast<double>(y)))
        y_vals.push_back(y);
    }

    std::ranges::sort(y_vals);
    if (y_vals.empty()) {
      samples.emplace_back(x_mid, T{0});
      return;
    }

    samples.emplace_back(x_mid, y_vals[0] - T{1});
    for (size_t i = 0; i + 1 < y_vals.size(); ++i) {
      if (y_vals[i + 1] - y_vals[i] > epsilon<T>)
        samples.emplace_back(x_mid, (y_vals[i] + y_vals[i + 1]) / T{2});
    }
    samples.emplace_back(x_mid, y_vals.back() + T{1});
  };

  if (critical_x.size() == 1) {
    sample_between(critical_x[0] - T{1}, critical_x[0]);
    sample_between(critical_x[0], critical_x[0] + T{1});
  } else {
    sample_between(critical_x[0], critical_x[0] + T{1});
    for (size_t i = 0; i + 1 < critical_x.size(); ++i)
      sample_between(critical_x[i], critical_x[i + 1]);
    sample_between(critical_x.back() - T{1}, critical_x.back());
  }

  return samples;
}

} // namespace geom
