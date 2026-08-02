#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] std::vector<T> van_der_corput_sequence(
    size_t n, size_t base) noexcept {
    std::vector<T> seq;
    seq.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        T val = T{0};
        T denom = T{1};
        size_t k = i;
        while (k > 0) {
            denom *= static_cast<T>(base);
            val += static_cast<T>(k % base) / denom;
            k /= base;
        }
        seq.push_back(val);
    }
    return seq;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> halton_sequence(
    size_t n, size_t base_x, size_t base_y) noexcept {
    auto sx = van_der_corput_sequence<T>(n, base_x);
    auto sy = van_der_corput_sequence<T>(n, base_y);
    std::vector<Point<T, 2>> pts;
    pts.reserve(n);
    for (size_t i = 0; i < n; ++i)
        pts.emplace_back(sx[i], sy[i]);
    return pts;
}

template <scalar T>
[[nodiscard]] T star_discrepancy(
    std::span<const Point<T, 2>> points) noexcept {
    size_t n = points.size();
    if (n == 0) return T{0};

    T max_diff = T{0};
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            T x = points[i].x();
            T y = points[j].y();
            if (x <= T{0} || y <= T{0}) continue;
            size_t cnt = 0;
            for (const auto& p : points)
                if (p.x() < x && p.y() < y) ++cnt;
            T diff = std::abs(static_cast<T>(cnt) / static_cast<T>(n) - x * y);
            if (diff > max_diff) max_diff = diff;
        }
    }
    return max_diff;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> stratified_sampling(
    size_t n, const BBox<T, 2>& region) {
    size_t grid = static_cast<size_t>(
        std::ceil(std::sqrt(static_cast<double>(n))));

    std::random_device rd;
    std::mt19937 gen(rd());

    T x0 = region.min().x();
    T x1 = region.max().x();
    T y0 = region.min().y();
    T y1 = region.max().y();
    T cw = (x1 - x0) / static_cast<T>(grid);
    T ch = (y1 - y0) / static_cast<T>(grid);

    std::vector<Point<T, 2>> samples;
    samples.reserve(n);
    for (size_t i = 0; i < grid && samples.size() < n; ++i) {
        for (size_t j = 0; j < grid && samples.size() < n; ++j) {
            std::uniform_real_distribution<double> dx(
                static_cast<double>(x0 + static_cast<T>(i) * cw),
                static_cast<double>(x0 + static_cast<T>(i + 1) * cw));
            std::uniform_real_distribution<double> dy(
                static_cast<double>(y0 + static_cast<T>(j) * ch),
                static_cast<double>(y0 + static_cast<T>(j + 1) * ch));
            samples.emplace_back(
                static_cast<T>(dx(gen)),
                static_cast<T>(dy(gen)));
        }
    }
    return samples;
}

} // namespace geom
