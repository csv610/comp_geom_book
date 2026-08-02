#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T, size_t Dim>
[[nodiscard]] T bipartite_matching_distance(
    const Point<T, Dim>& a, const Point<T, Dim>& b) noexcept
{
    return a.distance(b);
}

template <scalar T, size_t Dim, size_t target_dim>
[[nodiscard]] T distortion(
    const Point<T, Dim>& a,
    const Point<T, Dim>& b,
    const Point<T, target_dim>& a_emb,
    const Point<T, target_dim>& b_emb) noexcept
{
    T d_orig = a.distance(b);
    if (approx_zero(d_orig)) return T{1};
    T d_emb = a_emb.distance(b_emb);
    return d_emb / d_orig;
}

template <scalar T, size_t Dim, size_t target_dim>
[[nodiscard]] std::vector<Point<T, target_dim>> jl_embedding(
    std::span<const Point<T, Dim>> points,
    T epsilon)
{
    if (points.empty()) return {};

    // Johnson-Lindenstrauss: project to O(log N / epsilon^2) dimensions
    // using a random matrix with entries ~ N(0, 1/sqrt(target_dim))
    T scale = T{1} / std::sqrt(static_cast<T>(target_dim));
    std::mt19937 rng{42}; // deterministic seed for reproducibility
    std::normal_distribution<T> dist{T{0}, scale};

    // Generate projection matrix: target_dim x Dim
    std::vector<std::vector<T>> proj(target_dim);
    for (auto& row : proj) {
        row.reserve(Dim);
        for (size_t d = 0; d < Dim; ++d)
            row.push_back(dist(rng));
    }

    std::vector<Point<T, target_dim>> embedded;
    embedded.reserve(points.size());

    for (const auto& p : points) {
        Point<T, target_dim> ep;
        for (size_t k = 0; k < target_dim; ++k) {
            T sum = T{0};
            for (size_t d = 0; d < Dim; ++d)
                sum += proj[k][d] * p[d];
            ep[k] = sum;
        }
        embedded.push_back(ep);
    }

    return embedded;
}

} // namespace geom
