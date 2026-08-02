#include <geom/core/bbox.h>
#include <geom/core/point.h>
#include <geom/range_searching/kd_tree.h>

#include <print>
#include <random>
#include <vector>

namespace gm = geom;

int main() {
    std::mt19937 rng{42};
    std::uniform_real_distribution<double> dist{0.0, 10.0};

    std::vector<gm::Point2d> points(30);
    for (auto& p : points)
        p = gm::Point2d{dist(rng), dist(rng)};

    gm::KDTree<double, 2> tree{std::span<const gm::Point2d>{points}};

    std::println("=== KD-Tree Search ===");
    std::println("Points ({}):", points.size());
    for (const auto& p : points)
        std::println("  {}", p);

    gm::BBox2d query_box{{2.0, 2.0}, {5.0, 5.0}};
    auto range_result = tree.range_search(query_box);

    std::println("\nRange search:");
    std::println("  min: {}  max: {}", query_box.min(), query_box.max());
    std::println("  Found {} point(s):", range_result.size());
    for (const auto& p : range_result)
        std::println("    {}", p);

    gm::Point2d query_pt{4.5, 4.5};
    auto nn = tree.nearest_neighbor(query_pt);

    std::println("\nNearest neighbor search:");
    std::println("  Query: {}", query_pt);
    if (nn)
        std::println("  Nearest: {}  (distance: {})", *nn, query_pt.distance(*nn));

    auto k = size_t{5};
    auto knn = tree.k_nearest_neighbors(query_pt, k);

    std::println("\n{}-nearest neighbors:", k);
    std::println("  Query: {}", query_pt);
    for (const auto& p : knn)
        std::println("    {}  (distance: {})", p, query_pt.distance(p));

    return 0;
}
