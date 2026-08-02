#include <geom/space_filling/quadtree.h>
#include <gtest/gtest.h>

using namespace geom;

// -----------------------------------------------------------------------
// Build / insert
// -----------------------------------------------------------------------
TEST(QuadTreeTest, EmptyTree) {
  QuadTree<double> qt;
  EXPECT_EQ(qt.root(), nullptr);
}

TEST(QuadTreeTest, BuildEmpty) {
  QuadTree<double> qt;
  qt.build({});
  EXPECT_NE(qt.root(), nullptr);
  EXPECT_TRUE(qt.root()->points.empty());
}

TEST(QuadTreeTest, BuildSinglePoint) {
  QuadTree<double> qt;
  qt.build(std::vector<Point2d>{{3.0, 4.0}});
  ASSERT_NE(qt.root(), nullptr);
  EXPECT_EQ(qt.root()->points.size(), 1u);
}

TEST(QuadTreeTest, BuildMultiplePoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}};
  QuadTree<double> qt;
  qt.build(pts, 3);
  ASSERT_NE(qt.root(), nullptr);
  EXPECT_EQ(qt.root()->points.size(), 3u);
}

TEST(QuadTreeTest, InsertAfterBuild) {
  QuadTree<double> qt;
  qt.build(std::vector<Point2d>{{0.0, 0.0}});
  EXPECT_TRUE(qt.insert(Point2d(1.0, 1.0)));
}

TEST(QuadTreeTest, InsertExtendsRootBBox) {
  QuadTree<double> qt;
  EXPECT_TRUE(qt.insert(Point2d(0.0, 0.0)));
  EXPECT_TRUE(qt.insert(Point2d(10.0, 10.0)));
  ASSERT_NE(qt.root(), nullptr);
  EXPECT_EQ(qt.root()->bbox.min(), Point2d(0.0, 0.0));
  EXPECT_EQ(qt.root()->bbox.max(), Point2d(10.0, 10.0));
}

// -----------------------------------------------------------------------
// Query by region
// -----------------------------------------------------------------------
TEST(QuadTreeTest, QueryRegion) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0},
                           {1.0, 1.0}, {5.0, 5.0}};
  QuadTree<double> qt;
  qt.build(pts);
  BBox2d region({-0.5, -0.5}, {1.5, 1.5});
  auto result = qt.query(region);
  EXPECT_EQ(result.size(), 4u);
}

TEST(QuadTreeTest, QueryRegionEmpty) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}};
  QuadTree<double> qt;
  qt.build(pts);
  BBox2d region({10.0, 10.0}, {20.0, 20.0});
  EXPECT_TRUE(qt.query(region).empty());
}

TEST(QuadTreeTest, QueryRegionPartial) {
  std::vector<Point2d> pts{{0.0, 0.0}, {10.0, 10.0}};
  QuadTree<double> qt;
  qt.build(pts);
  BBox2d region({-1.0, -1.0}, {5.0, 5.0});
  auto result = qt.query(region);
  ASSERT_EQ(result.size(), 1u);
  EXPECT_EQ(result[0], Point2d(0.0, 0.0));
}

// -----------------------------------------------------------------------
// Query by radius
// -----------------------------------------------------------------------
TEST(QuadTreeTest, QueryRadius) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}};
  QuadTree<double> qt;
  qt.build(pts);
  auto result = qt.query(Point2d(0.0, 0.0), 1.5);
  EXPECT_EQ(result.size(), 2u);
}

TEST(QuadTreeTest, QueryRadiusZero) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}};
  QuadTree<double> qt;
  qt.build(pts);
  auto result = qt.query(Point2d(0.0, 0.0), 0.0);
  ASSERT_EQ(result.size(), 1u);
  EXPECT_EQ(result[0], Point2d(0.0, 0.0));
}

TEST(QuadTreeTest, QueryRadiusExact) {
  std::vector<Point2d> pts{{0.0, 0.0}, {3.0, 4.0}};
  QuadTree<double> qt;
  qt.build(pts);
  auto result = qt.query(Point2d(0.0, 0.0), 5.0);
  EXPECT_EQ(result.size(), 2u);
}

TEST(QuadTreeTest, QueryRadiusFiltersByDistance) {
  std::vector<Point2d> pts{{0.0, 0.0}, {10.0, 0.0}};
  QuadTree<double> qt;
  qt.build(pts);
  auto result = qt.query(Point2d(0.0, 0.0), 3.0);
  ASSERT_EQ(result.size(), 1u);
  EXPECT_EQ(result[0], Point2d(0.0, 0.0));
}

// -----------------------------------------------------------------------
// Custom capacity
// -----------------------------------------------------------------------
TEST(QuadTreeTest, CustomCapacity) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0},
                           {3.0, 3.0}, {4.0, 4.0}};
  QuadTree<double> qt;
  qt.build(pts, 5);
  ASSERT_NE(qt.root(), nullptr);
  EXPECT_TRUE(qt.root()->leaf);
  EXPECT_EQ(qt.root()->points.size(), 5u);
}

// -----------------------------------------------------------------------
// Insert into existing tree
// -----------------------------------------------------------------------
TEST(QuadTreeTest, InsertPoints) {
  QuadTree<double> qt;
  EXPECT_TRUE(qt.insert(Point2d(1.0, 2.0)));
  EXPECT_TRUE(qt.insert(Point2d(3.0, 4.0)));

  BBox2d region({0.0, 0.0}, {5.0, 5.0});
  auto result = qt.query(region);
  EXPECT_EQ(result.size(), 2u);
}

// -----------------------------------------------------------------------
// Many points / subdivision exercised
// -----------------------------------------------------------------------
TEST(QuadTreeTest, ManyPoints) {
  std::vector<Point2d> pts;
  for (int i = 0; i < 100; ++i)
    for (int j = 0; j < 100; ++j)
      pts.push_back({static_cast<double>(i), static_cast<double>(j)});

  QuadTree<double> qt;
  qt.build(pts);
  BBox2d region({10.0, 10.0}, {20.0, 20.0});
  auto result = qt.query(region);
  EXPECT_EQ(result.size(), 121u);
}

// -----------------------------------------------------------------------
// Integer points
// -----------------------------------------------------------------------
TEST(QuadTreeTest, IntegerPoints) {
  QuadTree<double> qt;
  qt.build(std::vector<Point2d>{{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}});
  BBox2d region({0.0, 0.0}, {1.0, 1.0});
  auto result = qt.query(region);
  EXPECT_EQ(result.size(), 2u);
}
