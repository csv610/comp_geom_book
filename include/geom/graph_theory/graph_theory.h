#pragma once

#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/core/concepts.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <queue>
#include <ranges>
#include <set>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] size_t crossing_number(std::span<const Segment<T, 2>> edges) noexcept {
    size_t result = 0;
    for (size_t i = 0; i < edges.size(); ++i) {
        for (size_t j = i + 1; j < edges.size(); ++j) {
            const auto& s1 = edges[i];
            const auto& s2 = edges[j];
            auto o1 = orientation(s1.a(), s1.b(), s2.a());
            auto o2 = orientation(s1.a(), s1.b(), s2.b());
            auto o3 = orientation(s2.a(), s2.b(), s1.a());
            auto o4 = orientation(s2.a(), s2.b(), s1.b());
            if (o1 == T{0} || o2 == T{0} || o3 == T{0} || o4 == T{0})
                continue;
            if ((o1 > T{0}) != (o2 > T{0}) && (o3 > T{0}) != (o4 > T{0}))
                ++result;
        }
    }
    return result;
}

template <scalar T>
[[nodiscard]] std::vector<size_t> planar_separator(
    const std::vector<Point<T, 2>>& vertices,
    const std::vector<std::pair<size_t, size_t>>& edges) noexcept {
    size_t n = vertices.size();
    if (n == 0) return {};

    std::vector<std::vector<size_t>> adj(n);
    for (const auto& [u, v] : edges) {
        if (u < n && v < n) {
            adj[u].push_back(v);
            adj[v].push_back(u);
        }
    }

    std::vector<int> layer(n, -1);
    std::queue<size_t> q;
    layer[0] = 0;
    q.push(0);
    while (!q.empty()) {
        size_t u = q.front(); q.pop();
        for (size_t v : adj[u]) {
            if (layer[v] == -1) {
                layer[v] = layer[u] + 1;
                q.push(v);
            }
        }
    }

    int max_layer = 0;
    for (int l : layer)
        if (l > max_layer) max_layer = l;
    if (max_layer < 2) return {};

    std::vector<size_t> layer_cnt(static_cast<size_t>(max_layer + 1), 0);
    for (int l : layer)
        if (l >= 0) ++layer_cnt[static_cast<size_t>(l)];

    size_t target = n / 2;
    size_t accum = 0;
    int best = 0;
    for (int l = 0; l <= max_layer; ++l) {
        accum += layer_cnt[static_cast<size_t>(l)];
        if (accum >= target) { best = l; break; }
    }

    std::vector<size_t> result;
    for (size_t i = 0; i < n; ++i)
        if (layer[i] == best)
            result.push_back(i);
    return result;
}

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>> unit_distance_graph(
    std::span<const Point<T, 2>> points) noexcept {
    std::vector<std::pair<size_t, size_t>> edges;
    for (size_t i = 0; i < points.size(); ++i) {
        for (size_t j = i + 1; j < points.size(); ++j) {
            auto d_sq = points[i].squared_distance(points[j]);
            if constexpr (floating_point<T>) {
                if (approx_equal(d_sq, T{1}))
                    edges.emplace_back(i, j);
            } else {
                if (d_sq == T{1})
                    edges.emplace_back(i, j);
            }
        }
    }
    return edges;
}

template <scalar T>
[[nodiscard]] std::vector<Segment<T, 2>> complete_bipartite_embedding(
    size_t m, size_t n) noexcept {
    std::vector<Segment<T, 2>> segments;
    segments.reserve(m * n);
    for (size_t i = 0; i < m; ++i)
        for (size_t j = 0; j < n; ++j)
            segments.emplace_back(
                Point<T, 2>(T(i), T{0}),
                Point<T, 2>(T(j), T{1}));
    return segments;
}

} // namespace geom
