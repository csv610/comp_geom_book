#include <geom/core/line.h>
#include <gtest/gtest.h>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(LineTest, DefaultConstruction) {
  Line2d l;
  EXPECT_EQ(l.a(), Point2d{});
  EXPECT_EQ(l.b(), Point2d{});
}

TEST(LineTest, ParameterConstruction) {
  Point2d a{1.0, 2.0}, b{3.0, 5.0};
  Line2d l(a, b);
  EXPECT_EQ(l.a(), a);
  EXPECT_EQ(l.b(), b);
}

// -----------------------------------------------------------------------
// Direction
// -----------------------------------------------------------------------
TEST(LineTest, Direction) {
  Line2d l({1.0, 2.0}, {4.0, 6.0});
  auto d = l.direction();
  EXPECT_EQ(d.x(), 3.0);
  EXPECT_EQ(d.y(), 4.0);
}

// -----------------------------------------------------------------------
// Point At
// -----------------------------------------------------------------------
TEST(LineTest, PointAtT0) {
  Line2d l({1.0, 2.0}, {4.0, 6.0});
  auto p = l.point_at(0.0);
  EXPECT_EQ(p, l.a());
}

TEST(LineTest, PointAtT1) {
  Line2d l({1.0, 2.0}, {4.0, 6.0});
  auto p = l.point_at(1.0);
  EXPECT_EQ(p, l.b());
}

TEST(LineTest, PointAtMid) {
  Line2d l({1.0, 2.0}, {5.0, 6.0});
  auto p = l.point_at(0.5);
  EXPECT_EQ(p, Point2d(3.0, 4.0));
}

// -----------------------------------------------------------------------
// Intersection (2D)
// -----------------------------------------------------------------------
TEST(LineTest, IntersectNonParallel) {
  Line2d l1({0.0, 0.0}, {1.0, 0.0});
  Line2d l2({0.0, 0.0}, {0.0, 1.0});
  auto p = l1.intersect(l2);
  ASSERT_TRUE(p.has_value());
  EXPECT_EQ(*p, Point2d(0.0, 0.0));
}

TEST(LineTest, IntersectOffset) {
  Line2d l1({0.0, 0.0}, {2.0, 0.0});
  Line2d l2({1.0, -1.0}, {1.0, 1.0});
  auto p = l1.intersect(l2);
  ASSERT_TRUE(p.has_value());
  EXPECT_EQ(*p, Point2d(1.0, 0.0));
}

TEST(LineTest, IntersectParallel) {
  Line2d l1({0.0, 0.0}, {1.0, 0.0});
  Line2d l2({0.0, 1.0}, {1.0, 1.0});
  auto p = l1.intersect(l2);
  EXPECT_FALSE(p.has_value());
}

TEST(LineTest, IntersectCoincident) {
  Line2d l1({0.0, 0.0}, {1.0, 0.0});
  Line2d l2({2.0, 0.0}, {3.0, 0.0});
  auto p = l1.intersect(l2);
  EXPECT_FALSE(p.has_value());
}

// -----------------------------------------------------------------------
// Distance to point
// -----------------------------------------------------------------------
TEST(LineTest, DistanceToPointOnLine) {
  Line2d l({0.0, 0.0}, {1.0, 0.0});
  EXPECT_NEAR(l.distance(Point2d(0.5, 0.0)), 0.0, 1e-10);
}

TEST(LineTest, DistanceToPointOffLine) {
  Line2d l({0.0, 0.0}, {1.0, 0.0});
  EXPECT_NEAR(l.distance(Point2d(0.5, 3.0)), 3.0, 1e-10);
}

TEST(LineTest, DistanceToPointDiagonal) {
  Line2d l({0.0, 0.0}, {1.0, 1.0});
  double d = l.distance(Point2d(1.0, 0.0));
  EXPECT_NEAR(d, std::sqrt(2.0) / 2.0, 1e-10);
}

TEST(LineTest, SquaredDistance) {
  Line2d l({0.0, 0.0}, {1.0, 0.0});
  EXPECT_NEAR(l.squared_distance(Point2d(0.5, 4.0)), 16.0, 1e-10);
}

// -----------------------------------------------------------------------
// Normal (2D)
// -----------------------------------------------------------------------
TEST(LineTest, NormalUnitVector) {
  Line2d l({0.0, 0.0}, {1.0, 0.0});
  auto n = l.normal();
  EXPECT_NEAR(n.norm(), 1.0, 1e-10);
  EXPECT_NEAR(n.x(), 0.0, 1e-10);
  EXPECT_EQ(n.y(), 1.0);
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(LineTest, Equality) {
  Line2d l1({0.0, 0.0}, {1.0, 0.0});
  Line2d l2({0.0, 0.0}, {1.0, 0.0});
  EXPECT_EQ(l1, l2);
}

TEST(LineTest, Inequality) {
  Line2d l1({0.0, 0.0}, {1.0, 0.0});
  Line2d l2({0.0, 0.0}, {0.0, 1.0});
  EXPECT_NE(l1, l2);
}

// -----------------------------------------------------------------------
// 3D Line
// -----------------------------------------------------------------------
TEST(LineTest, Line3Direction) {
  Line3d l({1.0, 2.0, 3.0}, {4.0, 6.0, 3.0});
  auto d = l.direction();
  EXPECT_EQ(d.x(), 3.0);
  EXPECT_EQ(d.y(), 4.0);
  EXPECT_EQ(d.z(), 0.0);
}

TEST(LineTest, Line3Distance) {
  Line3d l({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0});
  double d = l.distance(Point3d(0.0, 3.0, 4.0));
  EXPECT_NEAR(d, 5.0, 1e-10);
}
