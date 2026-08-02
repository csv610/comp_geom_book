#include <geom/core/point.h>
#include <geom/voronoi/fortune.h>

#include <print>
#include <random>
#include <vector>

namespace gm = geom;

int main() {
    std::mt19937 rng{42};
    std::uniform_real_distribution<double> dist{0.0, 20.0};

    std::vector<gm::Point2d> sites(12);
    for (auto& s : sites)
        s = gm::Point2d{dist(rng), dist(rng)};

    auto vd = gm::fortune_voronoi(std::span<const gm::Point2d>{sites});

    std::println("=== Voronoi Diagram (Fortune's Algorithm) ===");
    std::println("Sites ({}):", vd.sites.size());
    for (size_t i = 0; i < vd.sites.size(); ++i)
        std::println("  {}: {}", i, vd.sites[i]);

    std::println("\nVertices ({}):", vd.vertices.size());
    for (const auto& v : vd.vertices)
        std::println("  {}: {}", v.index, v.point);

    std::println("\nEdges ({}):", vd.edges.size());
    for (size_t i = 0; i < vd.edges.size(); ++i) {
        const auto& e = vd.edges[i];
        std::print("  {}: sites ({}, {})", i, e.left_site, e.right_site);
        if (e.start_vertex)
            std::print(" start={}", *e.start_vertex);
        if (e.end_vertex)
            std::print(" end={}", *e.end_vertex);
        if (e.is_finite())
            std::print(" [finite]");
        else if (e.is_ray())
            std::print(" [ray]");
        else
            std::print(" [line]");
        std::println("");
    }

    std::println("\nCells ({}):", vd.cells.size());
    for (const auto& c : vd.cells) {
        std::print("  site {}: edges [", c.site_index);
        for (size_t j = 0; j < c.edge_indices.size(); ++j) {
            if (j > 0) std::print(", ");
            std::print("{}", c.edge_indices[j]);
        }
        std::println("]");
    }

    return 0;
}
