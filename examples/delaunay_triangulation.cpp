#include <geom/core/point.h>
#include <geom/delaunay/delaunay.h>

#include <print>
#include <random>
#include <vector>

namespace gm = geom;

template <gm::scalar T>
bool verify_delaunay(const gm::DelaunayTriangulation<T>& dt) {
    auto& verts = dt.vertices;
    auto& tris  = dt.triangles;

    for (size_t ti = 0; ti < tris.size(); ++ti) {
        auto& tri = tris[ti];
        auto& a = verts[tri.v[0]];
        auto& b = verts[tri.v[1]];
        auto& c = verts[tri.v[2]];

        auto ax = a.x(), ay = a.y();
        auto bx = b.x(), by = b.y();
        auto cx = c.x(), cy = c.y();

        auto D = T{2} * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
        if (gm::approx_zero(D)) continue;
        auto a2 = ax * ax + ay * ay;
        auto b2 = bx * bx + by * by;
        auto c2 = cx * cx + cy * cy;
        auto cx_ = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / D;
        auto cy_ = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / D;
        auto r2 = (ax - cx_) * (ax - cx_) + (ay - cy_) * (ay - cy_);

        for (size_t pj = 0; pj < verts.size(); ++pj) {
            if (pj == tri.v[0] || pj == tri.v[1] || pj == tri.v[2]) continue;
            auto d2 = (verts[pj].x() - cx_) * (verts[pj].x() - cx_) +
                      (verts[pj].y() - cy_) * (verts[pj].y() - cy_);
            if (d2 < r2 - T{1e-9}) {
                std::println("  FAIL: triangle {} ({}, {}, {}) contains point {} in circumcircle", ti, tri.v[0], tri.v[1], tri.v[2], pj);
                return false;
            }
        }
    }
    return true;
}

int main() {
    std::mt19937 rng{42};
    std::uniform_real_distribution<double> dist{-5.0, 5.0};

    std::vector<gm::Point2d> points(15);
    for (auto& p : points)
        p = gm::Point2d{dist(rng), dist(rng)};

    auto dt = gm::delaunay_triangulation(std::span<const gm::Point2d>{points});

    std::println("=== Delaunay Triangulation ===");
    std::println("Points ({}):", dt.vertices.size());
    for (size_t i = 0; i < dt.vertices.size(); ++i)
        std::println("  {}: {}", i, dt.vertices[i]);

    std::println("\nTriangles ({}):", dt.triangles.size());
    for (size_t i = 0; i < dt.triangles.size(); ++i) {
        auto& t = dt.triangles[i];
        std::println("  {}: vertices ({}, {}, {})  adjacent ({}, {}, {})", i,
                     t.v[0], t.v[1], t.v[2],
                     t.t[0], t.t[1], t.t[2]);
    }

    std::println("\n--- Verification ---");
    if (verify_delaunay(dt))
        std::println("  Empty circumcircle property: PASSED");
    else
        std::println("  Empty circumcircle property: FAILED");

    return 0;
}
