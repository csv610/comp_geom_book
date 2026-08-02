#include <geom/convex_hull/andrew_monotone_chain.h>
#include <geom/convex_hull/graham_scan.h>
#include <geom/convex_hull/quickhull.h>
#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>

#include <algorithm>
#include <print>
#include <random>
#include <ranges>
#include <vector>

namespace gm = geom;

template <gm::scalar T>
bool on_hull_boundary(const gm::Polygon<T>& hull, const gm::Point<T, 2>& p) {
    for (size_t i = 0; i < hull.size(); ++i)
        if (hull.edge(i).contains(p))
            return true;
    return false;
}

int main() {
    std::mt19937 rng{42};
    std::uniform_real_distribution<double> dist{-10.0, 10.0};

    std::vector<gm::Point2d> points(20);
    for (auto& p : points)
        p = gm::Point2d{dist(rng), dist(rng)};

    std::println("=== Convex Hull (2D) ===");
    std::println("Input points ({}):", points.size());
    for (const auto& p : points)
        std::println("  {}", p);

    std::span<const gm::Point2d> pts_span{points};
    auto hull_andrew  = gm::convex_hull_andrew(pts_span);
    auto hull_graham  = gm::convex_hull_graham(pts_span);
    auto hull_quick   = gm::convex_hull_quickhull_2d(pts_span);

    auto print_hull = [](const auto& hull, std::string_view name) {
        std::println("\n{} hull ({} vertices):", name, hull.size());
        for (const auto& v : hull.vertices())
            std::println("  {}", v);
    };

    print_hull(hull_andrew,  "Andrew monotone chain");
    print_hull(hull_graham,  "Graham scan");
    print_hull(hull_quick,   "Quickhull 2D");

    auto verify = [&points](const gm::Polygon2d& hull, std::string_view name) {
        if (hull.size() < 3) {
            std::println("  {}: < 3 vertices, skipping verification", name);
            return;
        }

        bool ok = true;

        if (!hull.is_convex()) {
            std::println("  FAIL: {} hull is not convex", name);
            ok = false;
        }

        for (const auto& p : points)
            if (!hull.contains(p) && !on_hull_boundary(hull, p)) {
                std::println("  FAIL: {} hull does not contain point {}", name, p);
                ok = false;
            }

        std::print("  {}: convex={}, ccw={}, vertices={}", name,
                   hull.is_convex(), hull.is_ccw(), hull.size());
        if (ok) std::print("  PASSED");
        std::println("");
    };

    std::println("\n--- Verification ---");
    verify(hull_andrew, "Andrew");
    verify(hull_graham, "Graham");
    verify(hull_quick,  "Quickhull");

    return 0;
}
