#include <geom/core/segment.h>
#include <gtest/gtest.h>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(SegmentTest, DefaultConstruction) {
  Segment2d s;
  EXPECT_EQ(s.a(), Point2d{});
  EXPECT_EQ(s.b(), Point2d{});
}

TEST(SegmentTest, ParameterConstruction) {
  Point2d a{1.0, 2.0}, b{3.0, 5.0};
  Segment2d s(a, b);
  EXPECT_EQ(s.a(), a);
  EXPECT_EQ(s.b(), b);
}

// -----------------------------------------------------------------------
// Properties
// -----------------------------------------------------------------------
TEST(SegmentTest, Direction) {
  Segment2d s({1.0, 2.0}, {4.0, 6.0});
  auto d = s.direction();
  EXPECT_EQ(d.x(), 3.0);
  EXPECT_EQ(d.y(), 4.0);
}

TEST(SegmentTest, Length) {
  Segment2d s({0.0, 0.0}, {3.0, 4.0});
  EXPECT_DOUBLE_EQ(s.length(), 5.0);
}

TEST(SegmentTest, SquaredLength) {
  Segment2d s({0.0, 0.0}, {3.0, 4.0});
  EXPECT_EQ(s.squared_length(), 25.0);
}

TEST(SegmentTest, Midpoint) {
  Segment2d s({1.0, 2.0}, {5.0, 6.0});
  auto m = s.midpoint();
  EXPECT_EQ(m, Point2d(3.0, 4.0));
}

TEST(SegmentTest, PointAt) {
  Segment2d s({1.0, 2.0}, {5.0, 6.0});
  EXPECT_EQ(s.point_at(0.0), s.a());
  EXPECT_EQ(s.point_at(1.0), s.b());
  EXPECT_EQ(s.point_at(0.5), Point2d(3.0, 4.0));
}

TEST(SegmentTest, SupportingLine) {
  Segment2d s({1.0, 2.0}, {3.0, 5.0});
  auto l = s.supporting_line();
  EXPECT_EQ(l.a(), s.a());
  EXPECT_EQ(l.b(), s.b());
}

// -----------------------------------------------------------------------
// Contains
// -----------------------------------------------------------------------
TEST(SegmentTest, ContainsEndpoint) {
  Segment2d s({0.0, 0.0}, {3.0, 0.0});
  EXPECT_TRUE(s.contains(Point2d(0.0, 0.0)));
  EXPECT_TRUE(s.contains(Point2d(3.0, 0.0)));
}

TEST(SegmentTest, ContainsInterior) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_TRUE(s.contains(Point2d(2.0, 0.0)));
}

TEST(SegmentTest, DoesNotContainOffLine) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_FALSE(s.contains(Point2d(2.0, 1.0)));
}

TEST(SegmentTest, DoesNotContainBeyond) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_FALSE(s.contains(Point2d(5.0, 0.0)));
}

// -----------------------------------------------------------------------
// Intersection (2D)
// -----------------------------------------------------------------------
TEST(SegmentTest, IntersectCrossing) {
  Segment2d s1({0.0, 0.0}, {2.0, 2.0});
  Segment2d s2({0.0, 2.0}, {2.0, 0.0});
  auto p = s1.intersect(s2);
  ASSERT_TRUE(p.has_value());
  EXPECT_EQ(*p, Point2d(1.0, 1.0));
}

TEST(SegmentTest, IntersectEndpoint) {
  Segment2d s1({0.0, 0.0}, {2.0, 0.0});
  Segment2d s2({1.0, 0.0}, {1.0, 2.0});
  auto p = s1.intersect(s2);
  ASSERT_TRUE(p.has_value());
  EXPECT_EQ(*p, Point2d(1.0, 0.0));
}

TEST(SegmentTest, IntersectDisjoint) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({2.0, 0.0}, {3.0, 0.0});
  auto p = s1.intersect(s2);
  EXPECT_FALSE(p.has_value());
}

TEST(SegmentTest, IntersectParallelOffset) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({0.0, 1.0}, {1.0, 1.0});
  auto p = s1.intersect(s2);
  EXPECT_FALSE(p.has_value());
}

// -----------------------------------------------------------------------
// Distance to point
// -----------------------------------------------------------------------
TEST(SegmentTest, DistanceToPointOnSegment) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_NEAR(s.distance(Point2d(2.0, 0.0)), 0.0, 1e-10);
}

TEST(SegmentTest, DistanceToPointOffSegment) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_NEAR(s.distance(Point2d(2.0, 3.0)), 3.0, 1e-10);
}

TEST(SegmentTest, DistanceToPointBeyondEndpoint) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  double d = s.distance(Point2d(5.0, 0.0));
  EXPECT_NEAR(d, 1.0, 1e-10);
}

TEST(SegmentTest, SquaredDistance) {
  Segment2d s({0.0, 0.0}, {4.0, 0.0});
  EXPECT_NEAR(s.squared_distance(Point2d(2.0, 3.0)), 9.0, 1e-10);
}

// -----------------------------------------------------------------------
// Distance to segment
// -----------------------------------------------------------------------
TEST(SegmentTest, DistanceToSegmentIntersecting) {
  Segment2d s1({0.0, 0.0}, {2.0, 2.0});
  Segment2d s2({0.0, 2.0}, {2.0, 0.0});
  EXPECT_NEAR(s1.distance(s2), 0.0, 1e-10);
}

TEST(SegmentTest, DistanceToSegmentDisjoint) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({3.0, 0.0}, {4.0, 0.0});
  EXPECT_NEAR(s1.distance(s2), 2.0, 1e-10);
}

TEST(SegmentTest, DistanceToSegmentParallel) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({0.0, 1.0}, {1.0, 1.0});
  EXPECT_NEAR(s1.distance(s2), 1.0, 1e-10);
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(SegmentTest, Equality) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({0.0, 0.0}, {1.0, 0.0});
  EXPECT_EQ(s1, s2);
}

TEST(SegmentTest, Inequality) {
  Segment2d s1({0.0, 0.0}, {1.0, 0.0});
  Segment2d s2({0.0, 0.0}, {0.0, 1.0});
  EXPECT_NE(s1, s2);
}

// -----------------------------------------------------------------------
// 3D Segment
// -----------------------------------------------------------------------
TEST(SegmentTest, Segment3Length) {
  Segment3d s({0.0, 0.0, 0.0}, {2.0, 3.0, 6.0});
  EXPECT_DOUBLE_EQ(s.length(), 7.0);
}

TEST(SegmentTest, Segment3Contains) {
  Segment3d s({0.0, 0.0, 0.0}, {4.0, 4.0, 4.0});
  EXPECT_TRUE(s.contains(Point3d(2.0, 2.0, 2.0)));
  EXPECT_FALSE(s.contains(Point3d(2.0, 2.0, 3.0)));
}

// -----------------------------------------------------------------------
// Edge cases
// -----------------------------------------------------------------------
TEST(SegmentTest, ZeroLength) {
  Segment2d s({1.0, 2.0}, {1.0, 2.0});
  EXPECT_DOUBLE_EQ(s.length(), 0.0);
  EXPECT_TRUE(s.contains(Point2d(1.0, 2.0)));
}
