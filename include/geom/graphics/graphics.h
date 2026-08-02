#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/bbox.h>
#include <geom/core/matrix.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
class BVH;

template <scalar T>
BVH<T> bvh_accelerate(const std::vector<Point<T, 3>>&, const std::vector<std::array<size_t, 3>>&);

template <scalar T>
class Ray {
public:
    using value_type = T;

    constexpr Ray(const Point<T, 3>& origin, const Vector<T, 3>& direction) noexcept
        : origin_(origin), direction_(direction.normalized()) {}

    [[nodiscard]] constexpr const Point<T, 3>& origin() const noexcept { return origin_; }
    [[nodiscard]] constexpr const Vector<T, 3>& direction() const noexcept { return direction_; }

    [[nodiscard]] constexpr Point<T, 3> point_at(T t) const noexcept {
        return origin_ + direction_ * t;
    }

private:
    Point<T, 3> origin_;
    Vector<T, 3> direction_;
};

template <scalar T>
std::optional<T> moller_trumbore(
    const Ray<T>& ray,
    const Point<T, 3>& v0,
    const Point<T, 3>& v1,
    const Point<T, 3>& v2) {
    auto e1 = Vector<T, 3>(v0, v1);
    auto e2 = Vector<T, 3>(v0, v2);
    auto p = cross(ray.direction(), e2);
    T det = e1.dot(p);
    if (approx_zero(det)) return std::nullopt;
    T inv_det = T{1} / det;
    auto t_vec = Vector<T, 3>(v0, ray.origin());
    T u = t_vec.dot(p) * inv_det;
    if (u < T{0} || u > T{1}) return std::nullopt;
    auto q = cross(t_vec, e1);
    T v = ray.direction().dot(q) * inv_det;
    if (v < T{0} || u + v > T{1}) return std::nullopt;
    T t = e2.dot(q) * inv_det;
    if (t < T{0}) return std::nullopt;
    return t;
}

template <scalar T>
class BVH {
public:
    struct Triangle {
        Point<T, 3> v0, v1, v2;
        BBox<T, 3> bbox;
    };

    struct Node {
        BBox<T, 3> bbox;
        size_t left;
        size_t right;
        size_t tri_start;
        size_t tri_count;
        bool is_leaf;
    };

    BVH() = default;

    [[nodiscard]] const std::vector<Node>& nodes() const noexcept { return nodes_; }
    [[nodiscard]] const std::vector<Triangle>& triangles() const noexcept { return triangles_; }

    [[nodiscard]] std::optional<std::pair<T, size_t>> intersect(const Ray<T>& ray) const {
        if (nodes_.empty()) return std::nullopt;
        T best_t = std::numeric_limits<T>::max();
        size_t best_tri = static_cast<size_t>(-1);
        intersect_node(ray, 0, best_t, best_tri);
        if (best_tri == static_cast<size_t>(-1)) return std::nullopt;
        return std::pair{best_t, best_tri};
    }

private:
    std::vector<Node> nodes_;
    std::vector<Triangle> triangles_;

    void intersect_node(const Ray<T>& ray, size_t node_idx, T& best_t, size_t& best_tri) const {
        const auto& node = nodes_[node_idx];
        T t_min, t_max;
        if (!bbox_intersect(ray, node.bbox, t_min, t_max)) return;
        if (t_min > best_t) return;
        if (node.is_leaf) {
            for (size_t i = node.tri_start; i < node.tri_start + node.tri_count; ++i) {
                const auto& tri = triangles_[i];
                auto t = moller_trumbore(ray, tri.v0, tri.v1, tri.v2);
                if (t && *t < best_t) {
                    best_t = *t;
                    best_tri = i;
                }
            }
            return;
        }
        intersect_node(ray, node.left, best_t, best_tri);
        intersect_node(ray, node.right, best_t, best_tri);
    }

    static bool bbox_intersect(const Ray<T>& ray, const BBox<T, 3>& box, T& t_min, T& t_max) {
        t_min = T{0};
        t_max = std::numeric_limits<T>::max();
        for (size_t i = 0; i < 3; ++i) {
            T inv_d = T{1} / ((i == 0) ? ray.direction().x() :
                              (i == 1) ? ray.direction().y() : ray.direction().z());
            T t0 = ((i == 0 ? box.min().x() : i == 1 ? box.min().y() : box.min().z()) -
                    (i == 0 ? ray.origin().x() : i == 1 ? ray.origin().y() : ray.origin().z())) * inv_d;
            T t1 = ((i == 0 ? box.max().x() : i == 1 ? box.max().y() : box.max().z()) -
                    (i == 0 ? ray.origin().x() : i == 1 ? ray.origin().y() : ray.origin().z())) * inv_d;
            if (inv_d < T{0}) std::swap(t0, t1);
            t_min = std::max(t_min, t0);
            t_max = std::min(t_max, t1);
            if (t_max < t_min) return false;
        }
        return true;
    }

    friend BVH<T> bvh_accelerate<>(const std::vector<Point<T, 3>>&, const std::vector<std::array<size_t, 3>>&);
};

template <scalar T>
BVH<T> bvh_accelerate(
    const std::vector<Point<T, 3>>& vertices,
    const std::vector<std::array<size_t, 3>>& triangles) {
    BVH<T> bvh;
    bvh.triangles_.reserve(triangles.size());
    for (const auto& tri : triangles) {
        typename BVH<T>::Triangle t;
        t.v0 = vertices[tri[0]];
        t.v1 = vertices[tri[1]];
        t.v2 = vertices[tri[2]];
        t.bbox = BBox<T, 3>({t.v0, t.v1, t.v2});
        bvh.triangles_.push_back(t);
    }
    if (triangles.empty()) return bvh;
    std::vector<size_t> indices(triangles.size());
    std::iota(indices.begin(), indices.end(), size_t{0});
    auto build_rec = [&](auto& self, size_t start, size_t end) -> size_t {
        typename BVH<T>::Node node;
        BBox<T, 3> centroid_box;
        for (size_t i = start; i < end; ++i)
            centroid_box.extend(bvh.triangles_[indices[i]].bbox.center());
        node.bbox = centroid_box;
        size_t count = end - start;
        if (count <= 4) {
            node.is_leaf = true;
            node.tri_start = start;
            node.tri_count = count;
            bvh.nodes_.push_back(node);
            return bvh.nodes_.size() - 1;
        }
        auto ext = centroid_box.extent();
        int axis = 0;
        if (ext.y() > ext.x()) axis = 1;
        if (ext.z() > ext[axis]) axis = 2;
        auto proj = [&](const auto& tri) { return tri.bbox.center()[axis]; };
        std::sort(indices.begin() + static_cast<ptrdiff_t>(start),
                  indices.begin() + static_cast<ptrdiff_t>(end),
                  [&](size_t a, size_t b) { return proj(bvh.triangles_[a]) < proj(bvh.triangles_[b]); });
        size_t mid = start + count / 2;
        node.is_leaf = false;
        node.tri_start = start;
        node.tri_count = count;
        bvh.nodes_.push_back(node);
        size_t idx = bvh.nodes_.size() - 1;
        bvh.nodes_[idx].left = self(self, start, mid);
        bvh.nodes_[idx].right = self(self, mid, end);
        bvh.nodes_[idx].bbox = bvh.nodes_[bvh.nodes_[idx].left].bbox;
        bvh.nodes_[idx].bbox.extend(bvh.nodes_[bvh.nodes_[idx].right].bbox);
        return idx;
    };
    bvh.nodes_.reserve(triangles.size() * 2);
    build_rec(build_rec, size_t{0}, indices.size());
    std::vector<typename BVH<T>::Triangle> reordered;
    reordered.reserve(triangles.size());
    for (auto idx : indices)
        reordered.push_back(bvh.triangles_[idx]);
    bvh.triangles_ = std::move(reordered);
    if (!bvh.nodes_.empty()) {
        bvh.nodes_[0].tri_start = 0;
        bvh.nodes_[0].tri_count = triangles.size();
    }
    return bvh;
}

template <scalar T>
Point<T, 2> perspective_projection(const Point<T, 3>& p, T fov, T aspect, T near, T far) {
    T f = T{1} / std::tan(fov / T{2});
    if (approx_zero(p.z())) return Point<T, 2>{};
    T w = -p.z();
    T x = f * p.x() / (aspect * w);
    T y = f * p.y() / w;
    return Point<T, 2>{x, y};
}

template <scalar T>
Matrix<T, 4, 4> view_matrix(const Point<T, 3>& eye, const Point<T, 3>& target, const Vector<T, 3>& up) {
    Vector<T, 3> f(eye, target);
    f = f.normalized();
    Vector<T, 3> s = cross(f, up.normalized()).normalized();
    Vector<T, 3> u = cross(s, f);
    Matrix<T, 4, 4> m = Matrix<T, 4, 4>::identity();
    m(0, 0) = s.x(); m(0, 1) = s.y(); m(0, 2) = s.z();
    m(1, 0) = u.x(); m(1, 1) = u.y(); m(1, 2) = u.z();
    m(2, 0) = -f.x(); m(2, 1) = -f.y(); m(2, 2) = -f.z();
    m(0, 3) = -s.dot(Vector<T, 3>(eye));
    m(1, 3) = -u.dot(Vector<T, 3>(eye));
    m(2, 3) = f.dot(Vector<T, 3>(eye));
    return m;
}

} // namespace geom
