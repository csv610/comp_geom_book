#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/shortest_paths/shortest_paths.h>

#include <print>
#include <vector>

namespace gm = geom;

int main() {
    gm::Polygon2d outer{std::vector<gm::Point2d>{
        {0.0, 0.0}, {10.0, 0.0}, {10.0, 10.0}, {0.0, 10.0}
    }};

    gm::Polygon2d obstacle{std::vector<gm::Point2d>{
        {3.0, 3.0}, {7.0, 3.0}, {7.0, 7.0}, {3.0, 7.0}
    }};

    std::vector<gm::Polygon2d> obstacles{outer, obstacle};

    gm::Point2d start{1.0, 1.0};
    gm::Point2d goal {9.0, 9.0};

    gm::VisibilityGraph<double> vg;
    vg.compute(obstacles);
    auto path = vg.shortest_path(start, goal, std::span{obstacles});

    std::println("=== Shortest Path (Visibility Graph) ===");
    std::println("Outer boundary: {} vertices", outer.size());
    std::println("Obstacle:       {} vertices", obstacle.size());
    std::println("Start:  {}", start);
    std::println("Goal:   {}", goal);

    if (path.empty()) {
        std::println("No path found!");
        return 1;
    }

    double total = 0.0;
    std::println("\nPath ({} vertices):", path.size());
    for (size_t i = 0; i < path.size(); ++i) {
        std::println("  {}: {}", i, path[i]);
        if (i > 0)
            total += path[i - 1].distance(path[i]);
    }
    std::println("Total length: {:.6f}", total);

    return 0;
}
