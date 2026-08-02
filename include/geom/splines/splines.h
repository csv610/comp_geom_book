#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> bezier_curve(
    const std::array<Point<T, 2>, 4>& cp, size_t resolution) {
    if (resolution < 2) resolution = 2;
    std::vector<Point<T, 2>> curve;
    curve.reserve(resolution);
    for (size_t i = 0; i < resolution; ++i) {
        T t = static_cast<T>(i) / static_cast<T>(resolution - 1);
        T u = T{1} - t;
        T b0 = u * u * u;
        T b1 = T{3} * u * u * t;
        T b2 = T{3} * u * t * t;
        T b3 = t * t * t;
        curve.push_back(cp[0] * b0 + cp[1] * b1 + cp[2] * b2 + cp[3] * b3);
    }
    return curve;
}

template <scalar T>
[[nodiscard]] std::vector<std::array<size_t, 3>> bezier_surface(
    const std::array<std::array<Point<T, 3>, 4>, 4>& control_points,
    size_t res_u, size_t res_v) {
    std::vector<std::array<size_t, 3>> triangles;
    if (res_u < 2 || res_v < 2) return triangles;
    triangles.reserve(2 * (res_u - 1) * (res_v - 1));
    for (size_t i = 0; i < res_u - 1; ++i) {
        for (size_t j = 0; j < res_v - 1; ++j) {
            size_t idx = i * res_v + j;
            triangles.push_back({idx, idx + 1, idx + res_v});
            triangles.push_back({idx + 1, idx + res_v + 1, idx + res_v});
        }
    }
    return triangles;
}

template <scalar T>
[[nodiscard]] T bspline_basis(T t, size_t i, size_t k, const std::vector<T>& knots) {
    if (k == 0) {
        if (i + 1 >= knots.size()) return T{0};
        return (t >= knots[i] - epsilon<T> && t < knots[i + 1] + epsilon<T> &&
                !approx_equal(t, knots.back(), epsilon<T>))
                   ? T{1}
                   : T{0};
    }
    if (i + k + 1 >= knots.size()) return T{0};
    T left = T{0}, right = T{0};
    T d1 = knots[i + k] - knots[i];
    if (d1 > epsilon<T>)
        left = (t - knots[i]) / d1 * bspline_basis(t, i, k - 1, knots);
    T d2 = knots[i + k + 1] - knots[i + 1];
    if (d2 > epsilon<T>)
        right = (knots[i + k + 1] - t) / d2 * bspline_basis(t, i + 1, k - 1, knots);
    return left + right;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> bspline_curve(
    const std::vector<Point<T, 2>>& control_points,
    size_t degree,
    const std::vector<T>& knots,
    size_t resolution) {
    if (control_points.empty() || resolution < 2) return {};
    std::vector<Point<T, 2>> curve;
    curve.reserve(resolution);
    size_t n = control_points.size();
    size_t k = degree;
    T t_min = knots[k];
    T t_max = knots[n];
    for (size_t i = 0; i < resolution; ++i) {
        T t = t_min + (t_max - t_min) * static_cast<T>(i) / static_cast<T>(resolution - 1);
        if (approx_equal(t, t_max, epsilon<T>)) t = t_max - epsilon<T>;
        Point<T, 2> pt{};
        for (size_t j = 0; j < n; ++j) {
            T b = bspline_basis(t, j, k, knots);
            pt = pt + control_points[j] * b;
        }
        curve.push_back(pt);
    }
    return curve;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> nurbs_curve(
    const std::vector<Point<T, 3>>& control_points,
    const std::vector<T>& weights,
    size_t degree,
    const std::vector<T>& knots,
    size_t resolution) {
    if (control_points.empty() || weights.size() != control_points.size() || resolution < 2)
        return {};
    std::vector<Point<T, 3>> curve;
    curve.reserve(resolution);
    size_t n = control_points.size();
    size_t k = degree;
    T t_min = knots[k];
    T t_max = knots[n];
    for (size_t i = 0; i < resolution; ++i) {
        T t = t_min + (t_max - t_min) * static_cast<T>(i) / static_cast<T>(resolution - 1);
        if (approx_equal(t, t_max, epsilon<T>)) t = t_max - epsilon<T>;
        Point<T, 3> numerator{};
        T denominator = T{0};
        for (size_t j = 0; j < n; ++j) {
            T b = bspline_basis(t, j, k, knots);
            numerator = numerator + control_points[j] * (weights[j] * b);
            denominator += weights[j] * b;
        }
        if (approx_zero(denominator)) {
            curve.push_back(control_points[0]);
        } else {
            curve.push_back(numerator / denominator);
        }
    }
    return curve;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> catmull_rom_spline(
    std::span<const Point<T, 2>> control_points,
    size_t segments_per_span) {
    if (control_points.size() < 2 || segments_per_span < 1) return {};
    if (control_points.size() == 2) {
        std::vector<Point<T, 2>> result;
        result.reserve(segments_per_span + 1);
        for (size_t i = 0; i <= segments_per_span; ++i) {
            T t = static_cast<T>(i) / static_cast<T>(segments_per_span);
            result.push_back(control_points[0] + (control_points[1] - control_points[0]) * t);
        }
        return result;
    }
    std::vector<Point<T, 2>> result;
    size_t n = control_points.size();
    for (size_t i = 0; i < n - 1; ++i) {
        auto p0 = (i == 0) ? control_points[0] : control_points[i - 1];
        auto p1 = control_points[i];
        auto p2 = control_points[i + 1];
        auto p3 = (i + 2 < n) ? control_points[i + 2] : control_points[n - 1];
        for (size_t j = 0; j < segments_per_span; ++j) {
            T t = static_cast<T>(j) / static_cast<T>(segments_per_span);
            T t2 = t * t;
            T t3 = t2 * t;
            result.push_back(
                p1 + (p2 - p0) * (t * T{0.5}) +
                (p0 * T{2} - p1 * T{5} + p2 * T{4} - p3) * (t2 * T{0.5}) +
                (-p0 + p1 * T{3} - p2 * T{3} + p3) * (t3 * T{0.5}));
        }
    }
    result.push_back(control_points[n - 1]);
    return result;
}

} // namespace geom
