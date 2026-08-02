#pragma once

#include <geom/core/concepts.h>
#include <geom/core/line.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
[[nodiscard]] size_t tukey_depth(
    const Point<T, 2>& query, std::span<const Point<T, 2>> points) {
    if (points.size() < 2) return 0;
    size_t max_depth = points.size();
    for (size_t i = 0; i < points.size(); ++i) {
        for (size_t j = i + 1; j < points.size(); ++j) {
            T o1 = orientation(points[i], points[j], query);
            if (approx_zero(o1)) continue;
            size_t count = 0;
            for (const auto& p : points) {
                T o2 = orientation(points[i], points[j], p);
                if (o1 * o2 >= T{0}) ++count;
            }
            max_depth = std::min(max_depth, count);
        }
    }
    return max_depth;
}

template <scalar T>
[[nodiscard]] Point<T, 2> tukey_median(std::span<const Point<T, 2>> points) {
    if (points.empty()) return Point<T, 2>{};
    if (points.size() <= 2) {
        Point<T, 2> sum{};
        for (const auto& p : points) sum = sum + p;
        return sum / static_cast<T>(points.size());
    }
    T best_x = T{0}, best_y = T{0};
    size_t best_depth = 0;
    for (size_t cand = 0; cand < points.size(); ++cand) {
        for (size_t i = 0; i < points.size(); ++i) {
            for (size_t j = i + 1; j < points.size(); ++j) {
                T dx = points[j].y() - points[i].y();
                T dy = points[i].x() - points[j].x();
                T d = points[j].x() * points[i].y() - points[i].x() * points[j].y();
                T denom = dx * dx + dy * dy;
                if (approx_zero(denom)) continue;
                T t = -(dx * points[cand].x() + dy * points[cand].y() + d) / denom;
                Point<T, 2> proj{
                    points[cand].x() + dx * t,
                    points[cand].y() + dy * t};
                size_t depth = tukey_depth(proj, points);
                if (depth > best_depth) {
                    best_depth = depth;
                    best_x = proj.x();
                    best_y = proj.y();
                }
            }
        }
    }
    return Point<T, 2>{best_x, best_y};
}

template <scalar T>
[[nodiscard]] size_t regression_depth(
    const Line<T, 2>& line, std::span<const Point<T, 2>> points) {
    if (points.size() < 2) return 0;
    auto dir = line.direction();
    size_t min_flip = points.size();
    for (size_t i = 0; i < points.size(); ++i) {
        for (size_t j = i + 1; j < points.size(); ++j) {
            auto dir_ij = Vector<T, 2>(points[i], points[j]);
            T cross_val = cross(dir, dir_ij);
            if (approx_zero(cross_val)) continue;
            T line_val_i = cross(dir, Vector<T, 2>(line.a(), points[i]));
            T line_val_j = cross(dir, Vector<T, 2>(line.a(), points[j]));
            size_t count = 0;
            for (const auto& p : points) {
                T val = cross(dir_ij, Vector<T, 2>(points[i], p));
                if (val * line_val_i >= T{0}) ++count;
            }
            min_flip = std::min(min_flip, count);
        }
    }
    return min_flip;
}

template <scalar T>
class HuberEstimator {
public:
    [[nodiscard]] Line<T, 2> fit(std::span<const Point<T, 2>> data, T huber_k) const {
        if (data.size() < 2) return Line<T, 2>{};
        size_t n = data.size();
        T sum_x = T{0}, sum_y = T{0};
        for (const auto& p : data) {
            sum_x += p.x();
            sum_y += p.y();
        }
        T mean_x = sum_x / static_cast<T>(n);
        T mean_y = sum_y / static_cast<T>(n);
        T num = T{0}, den = T{0};
        for (const auto& p : data) {
            T dx = p.x() - mean_x;
            T dy = p.y() - mean_y;
            num += dx * dy;
            den += dx * dx;
        }
        T slope = approx_zero(den) ? T{0} : num / den;
        T intercept = mean_y - slope * mean_x;
        for (int iter = 0; iter < 50; ++iter) {
            T num_w = T{0}, den_w = T{0};
            T wsum = T{0};
            for (const auto& p : data) {
                T res = std::abs(p.y() - (slope * p.x() + intercept));
                T w = (res <= huber_k) ? T{1} : huber_k / res;
                wsum += w;
                num_w += w * p.x() * p.y();
                den_w += w * p.x() * p.x();
            }
            T w_mean_x = T{0}, w_mean_y = T{0};
            for (const auto& p : data) {
                T res = std::abs(p.y() - (slope * p.x() + intercept));
                T w = (res <= huber_k) ? T{1} : huber_k / res;
                w_mean_x += w * p.x();
                w_mean_y += w * p.y();
            }
            if (approx_zero(wsum)) break;
            w_mean_x /= wsum;
            w_mean_y /= wsum;
            T new_num = T{0}, new_den = T{0};
            for (const auto& p : data) {
                T res = std::abs(p.y() - (slope * p.x() + intercept));
                T w = (res <= huber_k) ? T{1} : huber_k / res;
                T dx = p.x() - w_mean_x;
                T dy = p.y() - w_mean_y;
                new_num += w * dx * dy;
                new_den += w * dx * dx;
            }
            T new_slope = approx_zero(new_den) ? T{0} : new_num / new_den;
            T new_intercept = w_mean_y - new_slope * w_mean_x;
            if (approx_equal(slope, new_slope, epsilon<T>) &&
                approx_equal(intercept, new_intercept, epsilon<T>))
                break;
            slope = new_slope;
            intercept = new_intercept;
        }
        Point<T, 2> a(mean_x - T{10}, slope * (mean_x - T{10}) + intercept);
        Point<T, 2> b(mean_x + T{10}, slope * (mean_x + T{10}) + intercept);
        return Line<T, 2>(a, b);
    }
};

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> convex_hull_outliers(
    const std::vector<Point<T, 2>>& points, T quantile) {
    if (points.size() < 4 || quantile <= T{0}) return {};
    if (quantile >= T{1}) {
        return points;
    }
    auto remaining = points;
    std::vector<Point<T, 2>> outliers;
    size_t peel_count = static_cast<size_t>(quantile * static_cast<T>(points.size()));
    if (peel_count == 0) return outliers;
    while (outliers.size() < peel_count && remaining.size() >= 3) {
        std::ranges::sort(remaining, [](const auto& a, const auto& b) {
            return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y());
        });
        auto [first, last] = std::ranges::unique(remaining);
        remaining.erase(first, last);
        if (remaining.size() < 3) {
            outliers.insert(outliers.end(), remaining.begin(), remaining.end());
            break;
        }
        std::vector<Point<T, 2>> hull;
        for (const auto& p : remaining) {
            while (hull.size() >= 2) {
                const auto& p1 = hull[hull.size() - 2];
                const auto& p2 = hull.back();
                if (orientation(p1, p2, p) <= T{0})
                    hull.pop_back();
                else
                    break;
            }
            hull.push_back(p);
        }
        size_t lower = hull.size();
        for (auto it = remaining.rbegin() + 1; it != remaining.rend(); ++it) {
            const auto& p = *it;
            while (hull.size() > lower) {
                const auto& p1 = hull[hull.size() - 2];
                const auto& p2 = hull.back();
                if (orientation(p1, p2, p) <= T{0})
                    hull.pop_back();
                else
                    break;
            }
            hull.push_back(p);
        }
        hull.pop_back();
        auto in_hull = [&](const Point<T, 2>& p) {
            for (const auto& h : hull)
                if (approx_equal(p.x(), h.x(), epsilon<T>) &&
                    approx_equal(p.y(), h.y(), epsilon<T>))
                    return true;
            return false;
        };
        std::vector<Point<T, 2>> next;
        for (const auto& p : remaining) {
            if (in_hull(p)) {
                outliers.push_back(p);
            } else {
                next.push_back(p);
            }
        }
        remaining = std::move(next);
    }
    if (outliers.size() > peel_count)
        outliers.resize(peel_count);
    return outliers;
}

} // namespace geom
