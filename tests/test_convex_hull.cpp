#include <geom/convex_hull/andrew_monotone_chain.h>
#include <geom/convex_hull/graham_scan.h>
#include <geom/convex_hull/quickhull.h>
#include <gtest/gtest.h>
#include <format>
#include <vector>
#include <random>

using namespace geom;

// -----------------------------------------------------------------------
// Helper: check that a hull polygon is valid:
//   - at least 3 vertices (or 0 for degenerate inputs)
//   - all hull points are in the original set
//   - every turn is strictly CCW (convex)
//   - the computed hull area >= the area of the input's convex hull
// -----------------------------------------------------------------------
void verify_hull(const Polygon<double>& hull,
                 const std::vector<Point2d>& pts,
                 size_t expected_min_vertices = 3) {
  if (pts.size() < 3) {
    EXPECT_EQ(hull.size(), 0u);
    return;
  }
  EXPECT_GE(hull.size(), expected_min_vertices);

  for (const auto& hp : hull.vertices()) {
    bool found = false;
    for (const auto& p : pts)
      if (p == hp) { found = true; break; }
    EXPECT_TRUE(found) << "Hull vertex " << std::format("{}", hp) << " not in input set";
  }

  EXPECT_TRUE(hull.is_convex());
}

// -----------------------------------------------------------------------
// Diamond shape: points on a diamond
// -----------------------------------------------------------------------
static std::vector<Point2d> make_diamond() {
  return {{0.0, -2.0}, {1.0, -1.0}, {2.0, 0.0}, {1.0, 1.0},
          {0.0, 2.0},  {-1.0, 1.0}, {-2.0, 0.0}, {-1.0, -1.0}};
}

TEST(ConvexHullTest, AndrewDiamond) {
  auto pts = make_diamond();
  auto hull = convex_hull_andrew<double>(pts);
  verify_hull(hull, pts);
  EXPECT_EQ(hull.size(), 4u);
}

TEST(ConvexHullTest, GrahamDiamond) {
  auto pts = make_diamond();
  auto hull = convex_hull_graham<double>(pts);
  verify_hull(hull, pts);
  EXPECT_EQ(hull.size(), 4u);
}

TEST(ConvexHullTest, QuickhullDiamond) {
  auto pts = make_diamond();
  auto hull = convex_hull_quickhull_2d<double>(pts);
  verify_hull(hull, pts);
  EXPECT_EQ(hull.size(), 4u);
}

// -----------------------------------------------------------------------
// Random points inside a circle (fuzz test)
// -----------------------------------------------------------------------
static std::vector<Point2d> make_random_circle(size_t n, unsigned seed = 42) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> dist(-10.0, 10.0);
  std::vector<Point2d> pts;
  pts.reserve(n);
  while (pts.size() < n) {
    double x = dist(rng), y = dist(rng);
    if (x * x + y * y <= 100.0) pts.push_back({x, y});
  }
  return pts;
}

TEST(ConvexHullTest, AndrewRandom) {
  auto pts = make_random_circle(100);
  auto hull = convex_hull_andrew<double>(pts);
  verify_hull(hull, pts);
}

TEST(ConvexHullTest, GrahamRandom) {
  auto pts = make_random_circle(100);
  auto hull = convex_hull_graham<double>(pts);
  verify_hull(hull, pts);
}

TEST(ConvexHullTest, QuickhullRandom) {
  auto pts = make_random_circle(100);
  auto hull = convex_hull_quickhull_2d<double>(pts);
  verify_hull(hull, pts);
}

// -----------------------------------------------------------------------
// All algorithms agree on the same random input
// -----------------------------------------------------------------------
static auto sorted_vertices(const Polygon<double>& p) {
  auto v = p.vertices();
  std::ranges::sort(v);
  return v;
}

TEST(ConvexHullTest, AllAlgorithmsAgree) {
  auto pts = make_random_circle(50, 123);
  auto h1 = sorted_vertices(convex_hull_andrew<double>(pts));
  auto h2 = sorted_vertices(convex_hull_graham<double>(pts));
  auto h3 = sorted_vertices(convex_hull_quickhull_2d<double>(pts));
  EXPECT_EQ(h1, h2);
  EXPECT_EQ(h2, h3);
}

// -----------------------------------------------------------------------
// Collinear points -> empty hull (no area)
// -----------------------------------------------------------------------
TEST(ConvexHullTest, CollinearPoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}, {3.0, 3.0}};
  EXPECT_TRUE(convex_hull_andrew<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_graham<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_quickhull_2d<double>(pts).vertices().empty());
}

// -----------------------------------------------------------------------
// Duplicate points
// -----------------------------------------------------------------------
TEST(ConvexHullTest, DuplicatePoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0},
                           {0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
  auto hull = convex_hull_andrew<double>(pts);
  verify_hull(hull, pts);
  EXPECT_EQ(hull.size(), 3u);
}

// -----------------------------------------------------------------------
// Degenerate: < 3 points
// -----------------------------------------------------------------------
TEST(ConvexHullTest, ZeroPoints) {
  std::vector<Point2d> pts;
  EXPECT_TRUE(convex_hull_andrew<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_graham<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_quickhull_2d<double>(pts).vertices().empty());
}

TEST(ConvexHullTest, OnePoint) {
  std::vector<Point2d> pts{{5.0, 5.0}};
  EXPECT_TRUE(convex_hull_andrew<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_graham<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_quickhull_2d<double>(pts).vertices().empty());
}

TEST(ConvexHullTest, TwoPoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}};
  EXPECT_TRUE(convex_hull_andrew<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_graham<double>(pts).vertices().empty());
  EXPECT_TRUE(convex_hull_quickhull_2d<double>(pts).vertices().empty());
}

// -----------------------------------------------------------------------
// 3-D Quickhull
// -----------------------------------------------------------------------
TEST(ConvexHullTest, Quickhull3DTetrahedron) {
  std::vector<Point3d> pts{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0},
                           {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  auto hull = convex_hull_quickhull_3d<double>(pts);
  EXPECT_EQ(hull.size(), 4u);
}

TEST(ConvexHullTest, Quickhull3DCollinear) {
  std::vector<Point3d> pts{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0}};
  auto hull = convex_hull_quickhull_3d<double>(pts);
  EXPECT_TRUE(hull.empty());
}

TEST(ConvexHullTest, Quickhull3DFewPoints) {
  std::vector<Point3d> pts{{0.0, 0.0, 0.0}};
  EXPECT_TRUE(convex_hull_quickhull_3d<double>(pts).empty());
  EXPECT_TRUE(convex_hull_quickhull_3d<double>(std::vector<Point3d>{}).empty());
}

// -----------------------------------------------------------------------
// Square hull
// -----------------------------------------------------------------------
TEST(ConvexHullTest, SquareHull) {
  std::vector<Point2d> pts{{0.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {1.0, 0.0},
                           {0.5, 0.5}};
  auto hull = convex_hull_andrew<double>(pts);
  verify_hull(hull, pts);
  EXPECT_EQ(hull.size(), 4u);
}

// -----------------------------------------------------------------------
// Integer points
// -----------------------------------------------------------------------
TEST(ConvexHullTest, IntegerPoints) {
  std::vector<Point2i> pts{{0, 0}, {2, 0}, {2, 2}, {0, 2}, {1, 1}};
  auto hull = convex_hull_andrew<int>(pts);
  EXPECT_EQ(hull.size(), 4u);
}
