#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

namespace detail {

template <scalar T>
[[nodiscard]] size_t find_bottom_left(const Polygon<T>& poly) {
    size_t idx = 0;
    for (size_t k = 1; k < poly.size(); ++k) {
        if (poly[k].y() < poly[idx].y() ||
            (poly[k].y() == poly[idx].y() && poly[k].x() < poly[idx].x()))
            idx = k;
    }
    return idx;
}

template <scalar T>
[[nodiscard]] int quadrant(const Point<T, 2>& v) noexcept {
    if (v.y() >= T{0}) return (v.x() >= T{0}) ? 1 : 2;
    return (v.x() < T{0}) ? 3 : 4;
}

template <scalar T>
[[nodiscard]] bool edge_angle_less(const Point<T, 2>& e1, const Point<T, 2>& e2) noexcept {
    int q1 = quadrant(e1), q2 = quadrant(e2);
    if (q1 != q2) return q1 < q2;
    T cr = cross(e1, e2);
    if (!approx_zero(cr)) return cr > T{0};
    return e1.squared_norm() < e2.squared_norm();
}

} // namespace detail

template <scalar T>
[[nodiscard]] Polygon<T> minkowski_sum(const Polygon<T>& a, const Polygon<T>& b) {
    size_t n = a.size(), m = b.size();
    if (n == 0 || m == 0) return Polygon<T>{};

    // Work with CCW copies
    Polygon<T> pa = a;
    Polygon<T> pb = b;
    pa.ensure_ccw();
    pb.ensure_ccw();

    size_t i = detail::find_bottom_left(pa);
    size_t j = detail::find_bottom_left(pb);

    std::vector<Point<T, 2>> result;
    result.reserve(n + m);

    size_t steps = 0;
    size_t ia = i, jb = j;
    while (steps < n + m) {
        result.push_back(pa[ia] + pb[jb]);

        // Edge vectors
        Point<T, 2> e1 = pa[(ia + 1) % n] - pa[ia];
        Point<T, 2> e2 = pb[(jb + 1) % m] - pb[jb];

        bool advance_a = false, advance_b = false;
        int cmp = 0; // -1: e1 smaller, 0: equal, 1: e2 smaller

        if (detail::edge_angle_less(e1, e2)) cmp = -1;
        else if (detail::edge_angle_less(e2, e1)) cmp = 1;

        if (cmp <= 0) advance_a = true;
        if (cmp >= 0) advance_b = true;

        if (advance_a) { ia = (ia + 1) % n; ++steps; }
        if (advance_b) { jb = (jb + 1) % m; ++steps; }
    }

    // Remove duplicate trailing vertex
    while (result.size() >= 2 && result.front() == result.back())
        result.pop_back();

    return Polygon<T>{std::move(result)};
}

template <scalar T>
[[nodiscard]] Polygon<T> minkowski_difference(const Polygon<T>& a, const Polygon<T>& b) {
    // A ⊖ B = A ⊕ (-B)
    std::vector<Point<T, 2>> neg_b;
    neg_b.reserve(b.size());
    for (size_t i = 0; i < b.size(); ++i)
        neg_b.push_back(-b[i]);
    std::ranges::reverse(neg_b);
    Polygon<T> negated_b{std::move(neg_b)};
    return minkowski_sum(a, negated_b);
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> lattice_points_in_polygon(const Polygon<T>& poly) {
    auto box = poly.bbox();
    T x0 = box.min().x(), x1 = box.max().x();
    T y0 = box.min().y(), y1 = box.max().y();

    int ix0 = static_cast<int>(std::ceil(static_cast<double>(x0)));
    int ix1 = static_cast<int>(std::floor(static_cast<double>(x1)));
    int iy0 = static_cast<int>(std::ceil(static_cast<double>(y0)));
    int iy1 = static_cast<int>(std::floor(static_cast<double>(y1)));

    std::vector<Point<T, 2>> points;
    for (int iy = iy0; iy <= iy1; ++iy) {
        for (int ix = ix0; ix <= ix1; ++ix) {
            Point<T, 2> p{static_cast<T>(ix), static_cast<T>(iy)};
            if (poly.contains(p))
                points.push_back(p);
        }
    }
    return points;
}

template <scalar T>
[[nodiscard]] std::array<T, 3> ehrhart_coefficients(const Polygon<T>& poly) {
    // Ehrhart polynomial L(P,t) = A·t² + (B/2)·t + 1
    // where A = area, B = number of boundary lattice points
    T boundary = T{0};
    for (size_t i = 0; i < poly.size(); ++i) {
        const auto& p = poly[i];
        const auto& q = poly[(i + 1) % poly.size()];
        auto dx = static_cast<long long>(std::llround(
            static_cast<double>(std::abs(q.x() - p.x()))));
        auto dy = static_cast<long long>(std::llround(
            static_cast<double>(std::abs(q.y() - p.y()))));
        if (dx == 0 && dy == 0) continue;
        boundary += static_cast<T>(std::gcd(dx, dy));
    }
    T area_val = poly.signed_area();
    // Pick's theorem: A = I + B/2 - 1  so coefficients are {A, B/2, 1}
    return {area_val, boundary / T{2}, T{1}};
}

} // namespace geom
