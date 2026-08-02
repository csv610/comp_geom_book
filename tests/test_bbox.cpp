#include <geom/core/bbox.h>
#include <gtest/gtest.h>
#include <vector>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(BBoxTest, DefaultConstruction) {
  BBox2d box;
  EXPECT_TRUE(box.empty());
}

TEST(BBoxTest, MinMaxConstruction) {
  BBox2d box({1.0, 2.0}, {5.0, 6.0});
  EXPECT_EQ(box.min(), Point2d(1.0, 2.0));
  EXPECT_EQ(box.max(), Point2d(5.0, 6.0));
}

TEST(BBoxTest, SinglePointConstruction) {
  BBox2d box(Point2d{3.0, 4.0});
  EXPECT_EQ(box.min(), Point2d(3.0, 4.0));
  EXPECT_EQ(box.max(), Point2d(3.0, 4.0));
}

TEST(BBoxTest, RangeConstruction) {
  std::vector<Point2d> pts{{1.0, 2.0}, {5.0, 6.0}, {3.0, 4.0}};
  BBox2d box(pts);
  EXPECT_EQ(box.min(), Point2d(1.0, 2.0));
  EXPECT_EQ(box.max(), Point2d(5.0, 6.0));
}

// -----------------------------------------------------------------------
// Properties
// -----------------------------------------------------------------------
TEST(BBoxTest, Extent) {
  BBox2d box({1.0, 2.0}, {5.0, 7.0});
  auto e = box.extent();
  EXPECT_EQ(e.x(), 4.0);
  EXPECT_EQ(e.y(), 5.0);
}

TEST(BBoxTest, Center) {
  BBox2d box({1.0, 2.0}, {5.0, 6.0});
  auto c = box.center();
  EXPECT_EQ(c, Point2d(3.0, 4.0));
}

TEST(BBoxTest, Area) {
  BBox2d box({1.0, 2.0}, {5.0, 6.0});
  EXPECT_EQ(box.area(), 16.0);
}

TEST(BBoxTest, Volume) {
  BBox2d box({1.0, 2.0}, {5.0, 6.0});
  EXPECT_EQ(box.volume(), 16.0);
}

TEST(BBoxTest, Volume3D) {
  BBox3d box({1.0, 2.0, 3.0}, {5.0, 6.0, 7.0});
  EXPECT_EQ(box.volume(), 64.0);
}

TEST(BBoxTest, SurfaceArea3D) {
  BBox3d box({0.0, 0.0, 0.0}, {1.0, 2.0, 3.0});
  EXPECT_EQ(box.surface_area(), 22.0);
}

// -----------------------------------------------------------------------
// Extend
// -----------------------------------------------------------------------
TEST(BBoxTest, ExtendPoint) {
  BBox2d box({0.0, 0.0}, {2.0, 2.0});
  box.extend(Point2d(3.0, 1.0));
  EXPECT_EQ(box.max(), Point2d(3.0, 2.0));
}

TEST(BBoxTest, ExtendBBox) {
  BBox2d box1({0.0, 0.0}, {2.0, 2.0});
  BBox2d box2({1.0, 1.0}, {3.0, 3.0});
  box1.extend(box2);
  EXPECT_EQ(box1.min(), Point2d(0.0, 0.0));
  EXPECT_EQ(box1.max(), Point2d(3.0, 3.0));
}

// -----------------------------------------------------------------------
// Contains
// -----------------------------------------------------------------------
TEST(BBoxTest, ContainsPointInside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_TRUE(box.contains(Point2d(2.0, 2.0)));
}

TEST(BBoxTest, ContainsPointOnEdge) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_TRUE(box.contains(Point2d(0.0, 0.0)));
  EXPECT_TRUE(box.contains(Point2d(4.0, 4.0)));
}

TEST(BBoxTest, ContainsPointOutside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_FALSE(box.contains(Point2d(5.0, 2.0)));
}

// -----------------------------------------------------------------------
// Intersects
// -----------------------------------------------------------------------
TEST(BBoxTest, IntersectsOverlapping) {
  BBox2d a({0.0, 0.0}, {2.0, 2.0});
  BBox2d b({1.0, 1.0}, {3.0, 3.0});
  EXPECT_TRUE(a.intersects(b));
}

TEST(BBoxTest, IntersectsNonOverlapping) {
  BBox2d a({0.0, 0.0}, {1.0, 1.0});
  BBox2d b({2.0, 2.0}, {3.0, 3.0});
  EXPECT_FALSE(a.intersects(b));
}

TEST(BBoxTest, IntersectsTouching) {
  BBox2d a({0.0, 0.0}, {1.0, 1.0});
  BBox2d b({1.0, 0.0}, {2.0, 1.0});
  EXPECT_TRUE(a.intersects(b));
}

// -----------------------------------------------------------------------
// Intersect (return intersection)
// -----------------------------------------------------------------------
TEST(BBoxTest, IntersectOverlapping) {
  BBox2d a({0.0, 0.0}, {3.0, 3.0});
  BBox2d b({1.0, 1.0}, {4.0, 4.0});
  auto r = a.intersect(b);
  ASSERT_TRUE(r.has_value());
  EXPECT_EQ(r->min(), Point2d(1.0, 1.0));
  EXPECT_EQ(r->max(), Point2d(3.0, 3.0));
}

TEST(BBoxTest, IntersectDisjoint) {
  BBox2d a({0.0, 0.0}, {1.0, 1.0});
  BBox2d b({2.0, 2.0}, {3.0, 3.0});
  auto r = a.intersect(b);
  EXPECT_FALSE(r.has_value());
}

// -----------------------------------------------------------------------
// Distance to point
// -----------------------------------------------------------------------
TEST(BBoxTest, SquaredDistancePointInside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_EQ(box.squared_distance(Point2d(2.0, 2.0)), 0.0);
}

TEST(BBoxTest, SquaredDistancePointOutside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_EQ(box.squared_distance(Point2d(5.0, 6.0)), 5.0);
}

TEST(BBoxTest, SquaredDistancePointDiagonal) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_EQ(box.squared_distance(Point2d(-1.0, -1.0)), 2.0);
}

// -----------------------------------------------------------------------
// Corner
// -----------------------------------------------------------------------
TEST(BBoxTest, Corner) {
  BBox2d box({1.0, 2.0}, {3.0, 5.0});
  EXPECT_EQ(box.corner(0), Point2d(1.0, 2.0));
  EXPECT_EQ(box.corner(1), Point2d(3.0, 2.0));
  EXPECT_EQ(box.corner(2), Point2d(1.0, 5.0));
  EXPECT_EQ(box.corner(3), Point2d(3.0, 5.0));
}

// -----------------------------------------------------------------------
// Clamp
// -----------------------------------------------------------------------
TEST(BBoxTest, ClampPointInside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_EQ(box.clamp(Point2d(2.0, 2.0)), Point2d(2.0, 2.0));
}

TEST(BBoxTest, ClampPointOutside) {
  BBox2d box({0.0, 0.0}, {4.0, 4.0});
  EXPECT_EQ(box.clamp(Point2d(-1.0, 5.0)), Point2d(0.0, 4.0));
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(BBoxTest, Equality) {
  BBox2d a({1.0, 2.0}, {5.0, 6.0});
  BBox2d b({1.0, 2.0}, {5.0, 6.0});
  EXPECT_EQ(a, b);
}

TEST(BBoxTest, Empty) {
  BBox2d box({1.0, 3.0}, {5.0, 2.0});
  EXPECT_TRUE(box.empty());
}

// -----------------------------------------------------------------------
// 3D BBox
// -----------------------------------------------------------------------
TEST(BBoxTest, BBox3D) {
  BBox3d box({0.0, 0.0, 0.0}, {1.0, 2.0, 3.0});
  EXPECT_EQ(box.center(), Point3d(0.5, 1.0, 1.5));
  EXPECT_EQ(box.volume(), 6.0);
}
