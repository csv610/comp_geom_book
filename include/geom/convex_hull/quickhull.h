#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <print>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

// Toggle verbose diagnostics (std::println) for debugging
inline constexpr bool quickhull_verbose = false;

// ---------------------------------------------------------------------------
// 2-D Quickhull
// ---------------------------------------------------------------------------

namespace detail {

/// Recursive step of the 2-D quickhull.
/// Given a directed edge (a -> b), finds the point farthest to the left of
/// it among `pts`, partitions the remaining points, and recurses.
template <scalar T>
void quickhull_2d_recursive(
    const Point<T, 2>& a, const Point<T, 2>& b,
    const std::vector<Point<T, 2>>& pts,
    std::vector<Point<T, 2>>& hull) {
    if (pts.empty()) return;

    // Point with the largest positive orientation (farthest left of a->b)
    auto max_it = std::ranges::max_element(pts, [&](const auto& p, const auto& q) {
        return orientation(a, b, p) < orientation(a, b, q);
    });

    T max_orient = orientation(a, b, *max_it);
    if (max_orient <= T{0}) return;

    const auto& c = *max_it;

    // Partition remaining points into those left of a->c and those left of c->b
    std::vector<Point<T, 2>> left_set, right_set;
    for (const auto& p : pts) {
        if (p == c) continue;
        T o1 = orientation(a, c, p);
        if (o1 > T{0}) {
            left_set.push_back(p);
        } else {
            T o2 = orientation(c, b, p);
            if (o2 > T{0}) right_set.push_back(p);
        }
    }

    quickhull_2d_recursive(a, c, left_set, hull);
    hull.push_back(c);
    quickhull_2d_recursive(c, b, right_set, hull);
}

} // namespace detail

/// Quickhull convex hull algorithm for 2-D points.
/// O(n log n) expected time.
///
/// @param points  Input set of 2-D points
/// @return        Convex hull as a CCW polygon, or an empty polygon for < 3 points
template <scalar T>
[[nodiscard]] Polygon<T> convex_hull_quickhull_2d(std::span<const Point<T, 2>> points) {
    if (points.size() < 3) {
        return {};
    }

    std::vector<Point<T, 2>> pts(points.begin(), points.end());
    std::ranges::sort(pts);
    auto [fe, le] = std::ranges::unique(pts);
    pts.erase(fe, le);

    if (pts.size() < 3) return {};

    // Find leftmost / rightmost points (minimum / maximum x)
    auto minmax_x = std::ranges::minmax_element(pts, [](const auto& a, const auto& b) {
        return a.x() < b.x();
    });
    const auto& left  = *minmax_x.min;
    const auto& right = *minmax_x.max;

    // Partition: points strictly left / right of the directed edge left->right
    std::vector<Point<T, 2>> left_set, right_set;
    for (const auto& p : pts) {
        if (p == left || p == right) continue;
        T o = orientation(left, right, p);
        if (o > T{0}) {
            left_set.push_back(p);
        } else if (o < T{0}) {
            right_set.push_back(p);
        }
    }

    std::vector<Point<T, 2>> hull;
    hull.reserve(pts.size());
    hull.push_back(left);
    detail::quickhull_2d_recursive(left, right, left_set, hull);
    hull.push_back(right);
    detail::quickhull_2d_recursive(right, left, right_set, hull);

    if (hull.size() < 3) return {};
    return Polygon<T>{std::move(hull)};
}

// ---------------------------------------------------------------------------
// 3-D Quickhull
// ---------------------------------------------------------------------------

/// Quickhull convex hull algorithm for 3-D points.
/// Returns the hull vertices (topology / faces are not preserved).
/// O(n log n) expected time.
///
/// @param points  Input set of 3-D points
/// @return        Vector of hull vertices, or an empty vector for < 4 points
template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> convex_hull_quickhull_3d(std::span<const Point<T, 3>> points) {
    if (points.size() < 4) return {};

    // -----------------------------------------------------------------------
    // Copy, sort & deduplicate
    // -----------------------------------------------------------------------
    std::vector<Point<T, 3>> verts(points.begin(), points.end());
    std::ranges::sort(verts);
    auto [first, last] = std::ranges::unique(verts);
    verts.erase(first, last);

    const size_t n = verts.size();
    if (n < 4) {
        if constexpr (quickhull_verbose)
            std::println(stderr, "convex_hull_quickhull_3d: need >= 4 unique points, got {}", n);
        return {};
    }

    // -----------------------------------------------------------------------
    // Internal face representation (triangle mesh)
    // -----------------------------------------------------------------------
    struct Face {
        int v[3];    // vertex indices, CCW when viewed from outside
        int f[3];    // adjacent faces (f[j] is opposite v[j])
        bool deleted;
    };

    std::vector<Face> faces;
    std::vector<std::vector<int>> outside;   // outside[i] = points outside face i

    // Helper: signed volume (positive ⟹ p is outside face fi)
    auto orient_face = [&](int fi, const Point<T, 3>& p) -> T {
        const auto& f = faces[fi];
        return orientation(verts[f.v[0]], verts[f.v[1]], verts[f.v[2]], p);
    };

    // -----------------------------------------------------------------------
    // Step 1 – find an initial tetrahedron
    // -----------------------------------------------------------------------

    // Extreme vertices along each axis
    auto argminmax = [&](auto proj) -> std::pair<size_t, size_t> {
        auto [min, max] = std::ranges::minmax_element(verts, std::less{}, proj);
        return {static_cast<size_t>(min - verts.begin()),
                static_cast<size_t>(max - verts.begin())};
    };

    auto [min_x, max_x] = argminmax([](const auto& p) { return p.x(); });
    auto [min_y, max_y] = argminmax([](const auto& p) { return p.y(); });
    auto [min_z, max_z] = argminmax([](const auto& p) { return p.z(); });

    // Find the pair of extreme points farthest apart
    auto dist2 = [&](size_t a, size_t b) { return verts[a].squared_distance(verts[b]); };

    size_t v0 = min_x, v1 = max_x;
    T d2 = dist2(v0, v1);

    std::array extreme_idx{min_x, max_x, min_y, max_y, min_z, max_z};
    for (size_t i = 0; i < 6; ++i) {
        for (size_t j = i + 1; j < 6; ++j) {
            T d = dist2(extreme_idx[i], extreme_idx[j]);
            if (d > d2) { d2 = d; v0 = extreme_idx[i]; v1 = extreme_idx[j]; }
        }
    }

    // v2 = point farthest from line (v0, v1)
    size_t v2 = n;
    d2 = T{0};
    for (size_t i = 0; i < n; ++i) {
        if (i == v0 || i == v1) continue;
        Point<T, 3> ba = verts[v1] - verts[v0];
        Point<T, 3> ia = verts[i] - verts[v0];
        T cross_norm2 = cross(ba, ia).squared_norm();
        if (cross_norm2 > d2) { d2 = cross_norm2; v2 = i; }
    }
    if (v2 == n) return {};          // all points collinear

    // v3 = point farthest from plane (v0, v1, v2)
    size_t v3 = n;
    d2 = T{0};
    for (size_t i = 0; i < n; ++i) {
        if (i == v0 || i == v1 || i == v2) continue;
        T vol = std::abs(orientation(verts[v0], verts[v1], verts[v2], verts[i]));
        if (vol > d2) { d2 = vol; v3 = i; }
    }
    if (v3 == n) return {};          // all points coplanar

    // Create a face with winding such that `opposite` is on the negative side
    auto make_outward_face = [&](int a, int b, int c, int opposite) -> std::array<int, 3> {
        if (orientation(verts[a], verts[b], verts[c], verts[opposite]) > T{0}) {
            return {a, c, b};
        }
        return {a, b, c};
    };

    auto face0 = make_outward_face(v1, v2, v3, v0);   // opposite v0
    auto face1 = make_outward_face(v2, v0, v3, v1);   // opposite v1
    auto face2 = make_outward_face(v0, v1, v3, v2);   // opposite v2
    auto face3 = make_outward_face(v1, v0, v2, v3);   // opposite v3

    auto add_face = [&](int a, int b, int c) -> int {
        faces.push_back({{a, b, c}, {-1, -1, -1}, false});
        outside.emplace_back();
        return static_cast<int>(faces.size()) - 1;
    };

    int f0 = add_face(face0[0], face0[1], face0[2]);
    int f1 = add_face(face1[0], face1[1], face1[2]);
    int f2 = add_face(face2[0], face2[1], face2[2]);
    int f3 = add_face(face3[0], face3[1], face3[2]);

    // Link adjacent faces by matching shared edges
    std::array face_ids{f0, f1, f2, f3};
    for (size_t ai = 0; ai < 4; ++ai) {
        auto& a = faces[face_ids[ai]];
        for (int aj = 0; aj < 3; ++aj) {
            if (a.f[aj] != -1) continue;   // already linked
            int e_a = a.v[(aj + 1) % 3];
            int e_b = a.v[(aj + 2) % 3];
            for (size_t bi = ai + 1; bi < 4; ++bi) {
                auto& b = faces[face_ids[bi]];
                for (int bj = 0; bj < 3; ++bj) {
                    int g_a = b.v[(bj + 1) % 3];
                    int g_b = b.v[(bj + 2) % 3];
                    if ((e_a == g_a && e_b == g_b) ||
                        (e_a == g_b && e_b == g_a)) {
                        a.f[aj] = face_ids[bi];
                        b.f[bj] = face_ids[ai];
                        goto edge_done;
                    }
                }
            }
            edge_done:;
        }
    }

    // -----------------------------------------------------------------------
    // Step 2 – assign points to faces
    // -----------------------------------------------------------------------
    for (size_t i = 0; i < n; ++i) {
        if (i == static_cast<size_t>(v0) || i == static_cast<size_t>(v1) ||
            i == static_cast<size_t>(v2) || i == static_cast<size_t>(v3))
            continue;

        for (int fi = 0; fi < 4; ++fi) {
            if (orient_face(fi, verts[i]) > T{0}) {
                outside[fi].push_back(static_cast<int>(i));
                break;
            }
        }
    }

    // -----------------------------------------------------------------------
    // Step 3 – main iteration: process faces with outside points
    // -----------------------------------------------------------------------
    while (true) {
        // Find the face with the farthest outside point
        int best_face = -1;
        int best_point = -1;
        T best_dist = T{0};

        for (int fi = 0; fi < static_cast<int>(faces.size()); ++fi) {
            if (faces[fi].deleted) continue;
            if (outside[fi].empty()) continue;

            // Scan outside points for this face to find the farthest
            auto farthest_it = std::ranges::max_element(outside[fi], [&](int a, int b) {
                return std::abs(orient_face(fi, verts[a])) <
                       std::abs(orient_face(fi, verts[b]));
            });
            T d = std::abs(orient_face(fi, verts[*farthest_it]));
            if (d > best_dist) {
                best_dist = d;
                best_face = fi;
                best_point = *farthest_it;
            }
        }

        if (best_face < 0) break;    // no outside points remain

        // -------------------------------------------------------------------
        // Step 3a – find all visible faces (BFS)
        // -------------------------------------------------------------------
        std::vector<int> visible;
        std::vector<bool> visited(faces.size(), false);
        std::vector<int> stack = {best_face};
        visited[best_face] = true;

        while (!stack.empty()) {
            int fi = stack.back();
            stack.pop_back();
            visible.push_back(fi);

            const auto& f = faces[fi];
            for (int j = 0; j < 3; ++j) {
                int nf = f.f[j];
                if (nf >= 0 && !visited[nf]) {
                    visited[nf] = true;
                    if (orient_face(nf, verts[best_point]) > T{0}) {
                        stack.push_back(nf);
                    }
                }
            }
        }

        // -------------------------------------------------------------------
        // Step 3b – find horizon edges
        // (edges shared by a visible and a non-visible face)
        // -------------------------------------------------------------------
        struct Edge { int from, to; };
        std::vector<Edge> horizon;

        for (int fi : visible) {
            const auto& f = faces[fi];
            for (int j = 0; j < 3; ++j) {
                int nf = f.f[j];
                if (nf < 0 || !visited[nf]) {
                    // nf is not visible → edge opposite v[j] is on the horizon
                    horizon.push_back({f.v[(j + 1) % 3], f.v[(j + 2) % 3]});
                }
            }
        }

        // Order horizon edges into a cycle
        std::vector<Edge> ordered;
        ordered.reserve(horizon.size());
        ordered.push_back(horizon.back());
        horizon.pop_back();

        while (!horizon.empty()) {
            int last_to = ordered.back().to;
            bool found = false;
            for (size_t i = 0; i < horizon.size(); ++i) {
                if (horizon[i].from == last_to) {
                    ordered.push_back(horizon[i]);
                    horizon.erase(horizon.begin() + static_cast<ptrdiff_t>(i));
                    found = true;
                    break;
                }
            }
            if (!found) break;   // malformed, but should not happen
        }

        // -------------------------------------------------------------------
        // Step 3c – create new faces from the point to each horizon edge
        // -------------------------------------------------------------------
        int m = static_cast<int>(ordered.size());
        std::vector<int> new_faces(m);

        {
            using std::swap;
            for (int i = 0; i < m; ++i) {
                int pi = best_point;
                int ei = ordered[i].from;
                int ej = ordered[i].to;
                int nf_idx = add_face(pi, ei, ej);
                new_faces[i] = nf_idx;
            }
        }

        // Connect new faces to each other and to non-visible neighbours
        for (int i = 0; i < m; ++i) {
            const auto& e = ordered[i];
            auto& nf = faces[new_faces[i]];

            // f[0] opposite v0 (best_point) → non-visible face across the horizon edge
            // Find the non-visible face sharing horizon edge (e.from, e.to)
            for (int fi : visible) {
                const auto& f = faces[fi];
                for (int j = 0; j < 3; ++j) {
                    int nf_idx = f.f[j];
                    if (nf_idx < 0 || !visited[nf_idx]) {
                        // Check if edge opposite v[j] matches (e.from, e.to)
                        int e_a = f.v[(j + 1) % 3];
                        int e_b = f.v[(j + 2) % 3];
                        if ((e_a == e.from && e_b == e.to) ||
                            (e_a == e.to && e_b == e.from)) {
                            // nf_idx is the non-visible face
                            nf.f[0] = nf_idx;
                            // Update the non-visible face's adjacency
                            for (int k = 0; k < 3; ++k) {
                                if (faces[nf_idx].f[k] == fi) {
                                    faces[nf_idx].f[k] = new_faces[i];
                                    break;
                                }
                            }
                            goto next_horizon_edge;
                        }
                    }
                }
            }
            next_horizon_edge:
            // f[1] opposite v1 (e.from) → next new face in cycle
            nf.f[1] = new_faces[(i + 1) % m];
            // f[2] opposite v2 (e.to) → previous new face in cycle
            nf.f[2] = new_faces[(i - 1 + m) % m];
        }

        // -------------------------------------------------------------------
        // Step 3d – reassign points from deleted faces to new faces
        // -------------------------------------------------------------------
        // Collect all outside points from visible (now deleted) faces
        std::vector<int> unassigned;
        for (int fi : visible) {
            for (int pi : outside[fi]) {
                if (pi != best_point) unassigned.push_back(pi);
            }
            outside[fi].clear();
            faces[fi].deleted = true;
        }

        // Distribute unassigned points among the new faces
        for (int pi : unassigned) {
            for (int fi : new_faces) {
                if (orient_face(fi, verts[pi]) > T{0}) {
                    outside[fi].push_back(pi);
                    break;
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Step 4 – collect hull vertices from non-deleted faces
    // -----------------------------------------------------------------------
    std::vector<bool> on_hull(n, false);
    for (const auto& f : faces) {
        if (!f.deleted) {
            on_hull[f.v[0]] = true;
            on_hull[f.v[1]] = true;
            on_hull[f.v[2]] = true;
        }
    }

    std::vector<Point<T, 3>> result;
    for (size_t i = 0; i < n; ++i) {
        if (on_hull[i]) result.push_back(verts[i]);
    }

    return result;
}

} // namespace geom
