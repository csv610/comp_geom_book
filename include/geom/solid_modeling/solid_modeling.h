#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/transform.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <memory>
#include <optional>
#include <ranges>
#include <vector>

namespace geom {

template <scalar T>
class PolyhedralMap;

template <scalar T>
class CSGNode {
public:
    enum Op { UNION, INTERSECTION, DIFFERENCE };

    explicit CSGNode(Polygon<T> primitive) noexcept
        : op_(UNION), primitive_(std::move(primitive)) {}

    CSGNode(Op op, std::unique_ptr<CSGNode> left, std::unique_ptr<CSGNode> right) noexcept
        : op_(op), left_(std::move(left)), right_(std::move(right)) {}

    [[nodiscard]] bool is_leaf() const noexcept { return !left_ && !right_; }

    [[nodiscard]] Op op() const noexcept { return op_; }

    [[nodiscard]] const Polygon<T>& primitive() const noexcept {
        return primitive_;
    }

    [[nodiscard]] const CSGNode* left() const noexcept { return left_.get(); }
    [[nodiscard]] const CSGNode* right() const noexcept { return right_.get(); }

    [[nodiscard]] std::vector<Polygon<T>> evaluate() const {
        if (is_leaf()) {
            return {primitive_};
        }
        auto left_result = left_ ? left_->evaluate() : std::vector<Polygon<T>>{};
        auto right_result = right_ ? right_->evaluate() : std::vector<Polygon<T>>{};
        switch (op_) {
        case UNION:
            return polygon_boolean_union_vec(left_result, right_result);
        case INTERSECTION: {
            std::vector<Polygon<T>> result;
            for (const auto& l : left_result) {
                for (const auto& r : right_result) {
                    auto isect = polygon_boolean_intersection(l, r);
                    if (isect) result.push_back(*isect);
                }
            }
            return result;
        }
        case DIFFERENCE:
            return polygon_boolean_difference_vec(left_result, right_result);
        }
        return {};
    }

private:
    Op op_;
    std::unique_ptr<CSGNode> left_;
    std::unique_ptr<CSGNode> right_;
    Polygon<T> primitive_;

    [[nodiscard]] static std::vector<Polygon<T>> polygon_boolean_union_vec(
        const std::vector<Polygon<T>>& a, const std::vector<Polygon<T>>& b) {
        std::vector<Polygon<T>> result = a;
        for (const auto& bp : b) {
            bool merged = false;
            for (auto& rp : result) {
                auto u = polygon_boolean_union(rp, bp);
                if (!u.empty() && u.size() == 1) {
                    rp = u[0];
                    merged = true;
                    break;
                }
            }
            if (!merged) result.push_back(bp);
        }
        return result;
    }

    [[nodiscard]] static std::vector<Polygon<T>> polygon_boolean_difference_vec(
        const std::vector<Polygon<T>>& a, const std::vector<Polygon<T>>& b) {
        std::vector<Polygon<T>> result = a;
        for (const auto& bp : b) {
            std::vector<Polygon<T>> next;
            for (const auto& rp : result) {
                auto diff = polygon_boolean_difference(rp, bp);
                next.insert(next.end(), diff.begin(), diff.end());
            }
            result = std::move(next);
        }
        return result;
    }
};

template <scalar T>
[[nodiscard]] std::vector<Polygon<T>> polygon_boolean_union(
    const Polygon<T>& a, const Polygon<T>& b) {
    if (a.size() < 3 || b.size() < 3) return {a, b};
    std::vector<Point<T, 2>> combined;
    combined.reserve(a.size() + b.size());
    for (size_t i = 0; i < a.size(); ++i)
        combined.push_back(a[i]);
    for (size_t i = 0; i < b.size(); ++i)
        combined.push_back(b[i]);
    std::ranges::sort(combined, [](const auto& p, const auto& q) {
        return p.x() < q.x() || (p.x() == q.x() && p.y() < q.y());
    });
    auto [first, last] = std::ranges::unique(combined);
    combined.erase(first, last);
    if (combined.size() < 3) return {a, b};
    std::vector<Point<T, 2>> hull;
    for (const auto& p : combined) {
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
    for (auto it = combined.rbegin() + 1; it != combined.rend(); ++it) {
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
    if (hull.size() < 3) return {a, b};
    return {Polygon<T>{std::move(hull)}};
}

template <scalar T>
[[nodiscard]] std::optional<Polygon<T>> polygon_boolean_intersection(
    const Polygon<T>& a, const Polygon<T>& b) {
    if (a.size() < 3 || b.size() < 3) return std::nullopt;
    auto a_box = a.bbox();
    auto b_box = b.bbox();
    if (!a_box.intersects(b_box)) return std::nullopt;
    std::vector<Point<T, 2>> clipped;
    for (size_t i = 0; i < a.size(); ++i) {
        if (b.contains(a[i]))
            clipped.push_back(a[i]);
    }
    for (size_t i = 0; i < b.size(); ++i) {
        if (a.contains(b[i]))
            clipped.push_back(b[i]);
    }
    for (size_t i = 0; i < a.size(); ++i) {
        auto e1 = a.edge(i);
        for (size_t j = 0; j < b.size(); ++j) {
            auto e2 = b.edge(j);
            auto p = e1.intersect(e2);
            if (p) {
                bool dup = false;
                for (const auto& q : clipped) {
                    if (approx_equal(p->x(), q.x(), epsilon<T>) &&
                        approx_equal(p->y(), q.y(), epsilon<T>)) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) clipped.push_back(*p);
            }
        }
    }
    if (clipped.size() < 3) return std::nullopt;
    std::ranges::sort(clipped, [](const auto& p, const auto& q) {
        return p.x() < q.x() || (p.x() == q.x() && p.y() < q.y());
    });
    auto [first, last] = std::ranges::unique(clipped);
    clipped.erase(first, last);
    if (clipped.size() < 3) return std::nullopt;
    Point<T, 2> center{};
    for (const auto& p : clipped)
        center = center + p;
    center = center / static_cast<T>(clipped.size());
    std::ranges::sort(clipped, [&center](const auto& p, const auto& q) {
        T ap = std::atan2(static_cast<double>(p.y() - center.y()),
                          static_cast<double>(p.x() - center.x()));
        T aq = std::atan2(static_cast<double>(q.y() - center.y()),
                          static_cast<double>(q.x() - center.x()));
        return ap < aq;
    });
    return Polygon<T>{std::move(clipped)};
}

template <scalar T>
[[nodiscard]] std::vector<Polygon<T>> polygon_boolean_difference(
    const Polygon<T>& a, const Polygon<T>& b) {
    if (a.size() < 3 || b.size() < 3) return {a};
    std::vector<Point<T, 2>> result;
    for (size_t i = 0; i < a.size(); ++i) {
        if (!b.contains(a[i]))
            result.push_back(a[i]);
    }
    for (size_t i = 0; i < a.size(); ++i) {
        auto e1 = a.edge(i);
        for (size_t j = 0; j < b.size(); ++j) {
            auto e2 = b.edge(j);
            auto p = e1.intersect(e2);
            if (p) {
                bool dup = false;
                for (const auto& q : result) {
                    if (approx_equal(p->x(), q.x(), epsilon<T>) &&
                        approx_equal(p->y(), q.y(), epsilon<T>)) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) result.push_back(*p);
            }
        }
    }
    if (result.size() < 3) return {a};
    std::ranges::sort(result, [](const auto& p, const auto& q) {
        return p.x() < q.x() || (p.x() == q.x() && p.y() < q.y());
    });
    auto [first, last] = std::ranges::unique(result);
    result.erase(first, last);
    if (result.size() < 3) return {a};
    Point<T, 2> center{};
    for (const auto& p : result)
        center = center + p;
    center = center / static_cast<T>(result.size());
    std::ranges::sort(result, [&center](const auto& p, const auto& q) {
        T ap = std::atan2(static_cast<double>(p.y() - center.y()),
                          static_cast<double>(p.x() - center.x()));
        T aq = std::atan2(static_cast<double>(q.y() - center.y()),
                          static_cast<double>(q.x() - center.x()));
        return ap < aq;
    });
    return {Polygon<T>{std::move(result)}};
}

template <scalar T>
[[nodiscard]] PolyhedralMap<T> b_rep_from_polygons(const std::vector<Polygon<T>>& faces) {
    return PolyhedralMap<T>(faces);
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> swept_volume(
    const Polygon<T>& profile,
    const std::vector<Transform3D<T>>& path) {
    if (path.empty()) return {};
    std::vector<Point<T, 3>> samples;
    auto base_verts = profile.vertices();
    samples.reserve(base_verts.size() * path.size());
    for (const auto& xform : path) {
        for (const auto& v : base_verts) {
            Point<T, 3> p3(v.x(), v.y(), T{0});
            samples.push_back(xform.apply(p3));
        }
    }
    return samples;
}

} // namespace geom
