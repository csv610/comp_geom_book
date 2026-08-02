#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/line.h>
#include <geom/core/plane.h>
#include <geom/core/bbox.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <optional>
#include <random>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace geom {

namespace detail {

template <scalar T>
T lp_2d_feasible(const Line<T, 2>& h1, const Line<T, 2>& h2, const Vector<T, 2>& obj) {
    auto d1 = h1.direction();
    auto d2 = h2.direction();
    T denom = cross(d1, d2);
    if (approx_zero(denom)) {
        auto d = h1.direction();
        T dot = d.dot(obj);
        if (approx_zero(dot)) return std::numeric_limits<T>::max();
        T t1 = h1.a().dot(obj);
        T t2 = h2.a().dot(obj);
        return dot > T{0} ? std::max(t1, t2) : std::min(t1, t2);
    }
    auto diff = h2.a() - h1.a();
    T t1 = cross(diff, d2.to_point()) / denom;
    return (h1.point_at(t1)).dot(obj);
}

} // namespace detail

template <scalar T>
std::optional<Point<T, 2>> seidel_lp_2d(const std::vector<Line<T, 2>>& halfplanes, const Vector<T, 2>& objective) {
    size_t n = halfplanes.size();
    if (n < 3) return std::nullopt;
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), size_t{0});
    std::shuffle(idx.begin(), idx.end(), std::mt19937{std::random_device{}()});
    auto obj = objective;
    auto intersect_line = [&](const Line<T, 2>& h) -> bool {
        auto d = h.direction();
        T dot = d.dot(obj);
        return dot < T{0};
    };
    std::optional<Point<T, 2>> opt;
    Line<T, 2> h0 = halfplanes[idx[0]];
    Line<T, 2> h1 = halfplanes[idx[1]];
    if (intersect_line(h0)) h0 = Line<T, 2>(h0.b(), h0.a());
    if (intersect_line(h1)) h1 = Line<T, 2>(h1.b(), h1.a());
    auto p = h0.intersect(h1);
    if (!p) return std::nullopt;
    opt = *p;
    for (size_t i = 2; i < n; ++i) {
        const auto& h = halfplanes[idx[i]];
        if (h.signed_distance(*opt) <= epsilon<T>) continue;
        auto d = h.direction();
        T dot = d.dot(obj);
        if (approx_zero(dot)) {
            return std::nullopt;
        }
        Line<T, 2> h_dir = h;
        if (dot < T{0}) h_dir = Line<T, 2>(h.b(), h.a());
        opt = std::nullopt;
        T best_val = -std::numeric_limits<T>::max();
        for (size_t j = 0; j < i; ++j) {
            auto candidate = h_dir.intersect(halfplanes[idx[j]]);
            if (candidate) {
                T val = candidate->dot(obj);
                if (val > best_val) {
                    best_val = val;
                    opt = candidate;
                }
            }
        }
        if (!opt) return std::nullopt;
    }
    return opt;
}

template <scalar T>
std::optional<Point<T, 3>> seidel_lp_3d(const std::vector<Plane<T>>& halfspaces, const Vector<T, 3>& objective) {
    size_t n = halfspaces.size();
    if (n < 4) return std::nullopt;
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), size_t{0});
    std::shuffle(idx.begin(), idx.end(), std::mt19937{std::random_device{}()});
    auto obj = objective;
    auto plane_intersection = [&](const Plane<T>& p1, const Plane<T>& p2, const Plane<T>& p3) -> std::optional<Point<T, 3>> {
        auto n1 = p1.normal();
        auto n2 = p2.normal();
        auto n3 = p3.normal();
        T det = n1.dot(cross(n2, n3));
        if (approx_zero(det)) return std::nullopt;
        auto d1 = -p1.signed_distance(Point<T, 3>{});
        auto d2 = -p2.signed_distance(Point<T, 3>{});
        auto d3 = -p3.signed_distance(Point<T, 3>{});
        T inv_det = T{1} / det;
        return Point<T, 3>{
            (cross(n2, n3).dot(Vector<T,3>(d1, d2, d3))) * inv_det,
            (cross(n3, n1).dot(Vector<T,3>(d1, d2, d3))) * inv_det,
            (cross(n1, n2).dot(Vector<T,3>(d1, d2, d3))) * inv_det
        };
    };
    std::optional<Point<T, 3>> opt;
    {
        auto h0 = halfspaces[idx[0]];
        auto h1 = halfspaces[idx[1]];
        auto h2 = halfspaces[idx[2]];
        if (h0.normal().dot(obj) < T{0}) h0 = Plane<T>(h0.point(), -h0.normal());
        if (h1.normal().dot(obj) < T{0}) h1 = Plane<T>(h1.point(), -h1.normal());
        if (h2.normal().dot(obj) < T{0}) h2 = Plane<T>(h2.point(), -h2.normal());
        opt = plane_intersection(h0, h1, h2);
        if (!opt) return std::nullopt;
    }
    for (size_t i = 3; i < n; ++i) {
        const auto& h = halfspaces[idx[i]];
        if (h.signed_distance(*opt) <= epsilon<T>) continue;
        T dot = h.normal().dot(obj);
        if (approx_zero(dot)) return std::nullopt;
        Plane<T> h_dir = h;
        if (dot < T{0}) h_dir = Plane<T>(h.point(), -h.normal());
        opt = std::nullopt;
        T best_val = -std::numeric_limits<T>::max();
        for (size_t j = 0; j < i; ++j) {
            for (size_t k = j + 1; k < i; ++k) {
                auto candidate = plane_intersection(h_dir, halfspaces[idx[j]], halfspaces[idx[k]]);
                if (candidate) {
                    bool feasible = true;
                    for (size_t m = 0; m < i; ++m) {
                        if (m == j || m == k) continue;
                        if (halfspaces[idx[m]].signed_distance(*candidate) > epsilon<T>) {
                            feasible = false;
                            break;
                        }
                    }
                    if (feasible) {
                        T val = candidate->dot(obj);
                        if (val > best_val) {
                            best_val = val;
                            opt = candidate;
                        }
                    }
                }
            }
        }
        if (!opt) return std::nullopt;
    }
    return opt;
}

namespace detail {

template <scalar T>
std::pair<Point<T, 2>, T> sec_welzl(std::span<const Point<T, 2>> pts, std::vector<Point<T, 2>> boundary, size_t n, size_t b) {
    if (b == 3) {
        const auto& a = boundary[0];
        const auto& b0 = boundary[1];
        const auto& c = boundary[2];
        BBox<T, 2> box;
        box.extend(a); box.extend(b0); box.extend(c);
        Point<T, 2> center = box.center();
        T r2 = center.squared_distance(a);
        return {center, std::sqrt(r2)};
    }
    if (n == 0) {
        if (b == 0) return {Point<T, 2>{}, T{0}};
        if (b == 1) return {boundary[0], T{0}};
        if (b == 2) {
            Point<T, 2> mid = (boundary[0] + boundary[1]) / T{2};
            return {mid, mid.distance(boundary[0])};
        }
    }
    size_t last = n - 1;
    auto result = sec_welzl(pts.first(last), boundary, last, b);
    if (result.second >= result.first.distance(pts[last])) return result;
    boundary.push_back(pts[last]);
    return sec_welzl(pts.first(last), boundary, last, b + 1);
}

template <scalar T>
std::pair<Point<T, 3>, T> sec_welzl_3d(std::span<const Point<T, 3>> pts, std::vector<Point<T, 3>> boundary, size_t n, size_t b) {
    if (b == 4) {
        Point<T, 3> c{};
        for (const auto& p : boundary) c = c + p;
        c = c / T(b);
        T r2 = T{0};
        for (const auto& p : boundary) {
            T d2 = c.squared_distance(p);
            if (d2 > r2) r2 = d2;
        }
        return {c, std::sqrt(r2)};
    }
    if (n == 0) {
        if (b == 0) return {Point<T, 3>{}, T{0}};
        if (b == 1) return {boundary[0], T{0}};
        if (b == 2) {
            Point<T, 3> mid = (boundary[0] + boundary[1]) / T{2};
            return {mid, mid.distance(boundary[0])};
        }
        if (b == 3) {
            Point<T, 3> c = (boundary[0] + boundary[1] + boundary[2]) / T{3};
            T r2 = c.squared_distance(boundary[0]);
            return {c, std::sqrt(r2)};
        }
    }
    size_t last = n - 1;
    auto result = sec_welzl_3d(pts.first(last), boundary, last, b);
    if (result.second >= result.first.distance(pts[last])) return result;
    boundary.push_back(pts[last]);
    return sec_welzl_3d(pts.first(last), boundary, last, b + 1);
}

} // namespace detail

template <scalar T>
std::pair<Point<T, 2>, T> smallest_enclosing_circle(std::span<const Point<T, 2>> points) {
    std::vector<Point<T, 2>> pts(points.begin(), points.end());
    std::shuffle(pts.begin(), pts.end(), std::mt19937{std::random_device{}()});
    std::vector<Point<T, 2>> boundary;
    return detail::sec_welzl<T>(pts, boundary, pts.size(), 0);
}

template <scalar T>
std::pair<Point<T, 3>, T> smallest_enclosing_sphere(std::span<const Point<T, 3>> points) {
    std::vector<Point<T, 3>> pts(points.begin(), points.end());
    std::shuffle(pts.begin(), pts.end(), std::mt19937{std::random_device{}()});
    std::vector<Point<T, 3>> boundary;
    return detail::sec_welzl_3d<T>(pts, boundary, pts.size(), 0);
}

} // namespace geom
