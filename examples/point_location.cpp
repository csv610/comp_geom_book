#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/point_location/trapezoidal_map.h>

#include <print>
#include <vector>

namespace gm = geom;

int main() {
    // Non-intersecting segments for a robust trapezoidal map.
    // Each segment is interior-disjoint from the others.
    std::vector<gm::Segment2d> segments = {
        {{1.0, 1.0}, {9.0, 1.0}},
        {{1.0, 3.0}, {4.0, 3.0}},
        {{6.0, 3.0}, {9.0, 3.0}},
        {{1.0, 5.0}, {3.0, 5.0}},
        {{5.0, 5.0}, {9.0, 5.0}},
        {{1.0, 7.0}, {9.0, 7.0}},
    };

    gm::TrapezoidalMap<double> tmap;
    bool built = tmap.build(segments);

    std::println("=== Trapezoidal Map / Point Location ===");
    std::println("{} non-intersecting segments:", segments.size());
    for (size_t i = 0; i < segments.size(); ++i)
        std::println("  {}: {} -> {}", i, segments[i].a(), segments[i].b());

    if (!built) {
        std::println("FAILED to build trapezoidal map");
        return 1;
    }

    std::println("\nPoint location queries:");
    std::vector<gm::Point2d> queries = {
        {0.5, 0.5}, {5.0, 0.5},
        {2.0, 2.0}, {7.0, 2.0},
        {2.5, 4.0}, {7.5, 4.0},
        {3.5, 6.0}, {5.0, 6.0},
        {5.0, 8.0},
    };

    for (const auto& q : queries) {
        size_t trap = tmap.locate(q);
        std::println("  {} -> trapezoid {}", q, trap);
    }

    return 0;
}
