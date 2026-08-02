#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> poisson_process(
    const BBox<T, 2>& region, T intensity) {
    std::random_device rd;
    std::mt19937 gen(rd());

    T area = region.area();
    std::poisson_distribution<int> pois(
        static_cast<double>(intensity) * static_cast<double>(area));
    size_t n = static_cast<size_t>(std::max(pois(gen), 0));

    std::uniform_real_distribution<double> dx(
        static_cast<double>(region.min().x()),
        static_cast<double>(region.max().x()));
    std::uniform_real_distribution<double> dy(
        static_cast<double>(region.min().y()),
        static_cast<double>(region.max().y()));

    std::vector<Point<T, 2>> points;
    points.reserve(n);
    for (size_t i = 0; i < n; ++i)
        points.emplace_back(static_cast<T>(dx(gen)),
                           static_cast<T>(dy(gen)));
    return points;
}

template <scalar T>
[[nodiscard]] std::vector<T> ripley_k_function(
    std::span<const Point<T, 2>> points,
    const BBox<T, 2>& region,
    std::span<const T> radii) noexcept {
    size_t n = points.size();
    if (n < 2) return std::vector<T>(radii.size(), T{0});

    T area = region.area();
    T scale = area / static_cast<T>(n * (n - 1));

    std::vector<T> result;
    result.reserve(radii.size());
    for (T r : radii) {
        size_t cnt = 0;
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                if (i != j && points[i].squared_distance(points[j]) <= r * r)
                    ++cnt;
        result.push_back(static_cast<T>(cnt) * scale);
    }
    return result;
}

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>> random_geometric_graph(
    std::span<const Point<T, 2>> points, T radius) noexcept {
    T r_sq = radius * radius;
    std::vector<std::pair<size_t, size_t>> edges;
    for (size_t i = 0; i < points.size(); ++i)
        for (size_t j = i + 1; j < points.size(); ++j)
            if (points[i].squared_distance(points[j]) <= r_sq)
                edges.emplace_back(i, j);
    return edges;
}

template <scalar T>
[[nodiscard]] T pair_correlation(
    std::span<const Point<T, 2>> points, T radius) noexcept {
    size_t n = points.size();
    if (n < 2) return T{0};

    BBox<T, 2> bbox(points);
    T area = bbox.area();
    if (area <= T{0}) return T{0};

    T bw = radius * T{0.05};
    if (bw < epsilon<T>) bw = epsilon<T>;

    size_t cnt = 0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) {
            T d = points[i].distance(points[j]);
            if (d >= radius - bw && d <= radius + bw)
                ++cnt;
        }

    T inner = std::max(radius - bw, T{0});
    T outer = radius + bw;
    T annulus = std::numbers::pi_v<T> * (outer * outer - inner * inner);
    T expected = static_cast<T>(n * (n - 1)) * annulus / area;
    return expected > T{0} ? static_cast<T>(cnt) / expected : T{0};
}

} // namespace geom
