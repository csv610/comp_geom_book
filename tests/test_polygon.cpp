#include <geom/core/polygon.h>
#include <gtest/gtest.h>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(PolygonTest, DefaultConstruction) {
  Polygon2d poly;
  EXPECT_EQ(poly.size(), 0u);
}

TEST(PolygonTest, VectorConstruction) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_EQ(poly.size(), 3u);
}

// -----------------------------------------------------------------------
// Area
// -----------------------------------------------------------------------
TEST(PolygonTest, TriangleArea) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_DOUBLE_EQ(poly.area(), 0.5);
}

TEST(PolygonTest, SignedAreaPositiveCCW) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_GT(poly.signed_area(), 0.0);
}

TEST(PolygonTest, SignedAreaNegativeCW) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}});
  EXPECT_LT(poly.signed_area(), 0.0);
}

TEST(PolygonTest, QuadArea) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_DOUBLE_EQ(poly.area(), 4.0);
}

// -----------------------------------------------------------------------
// is_ccw
// -----------------------------------------------------------------------
TEST(PolygonTest, IsCCWTrue) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_TRUE(poly.is_ccw());
}

TEST(PolygonTest, IsCCWFalse) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}});
  EXPECT_FALSE(poly.is_ccw());
}

// -----------------------------------------------------------------------
// Reverse / ensure_ccw
// -----------------------------------------------------------------------
TEST(PolygonTest, Reverse) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}});
  poly.reverse();
  EXPECT_TRUE(poly.is_ccw());
}

TEST(PolygonTest, EnsureCCW) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}});
  poly.ensure_ccw();
  EXPECT_TRUE(poly.is_ccw());
}

// -----------------------------------------------------------------------
// is_convex
// -----------------------------------------------------------------------
TEST(PolygonTest, IsConvexTriangle) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_TRUE(poly.is_convex());
}

TEST(PolygonTest, IsConvexQuad) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_TRUE(poly.is_convex());
}

TEST(PolygonTest, IsNotConvex) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {1.0, 1.0}, {0.0, 2.0}});
  EXPECT_FALSE(poly.is_convex());
}

// -----------------------------------------------------------------------
// contains (point-in-polygon)
// -----------------------------------------------------------------------
TEST(PolygonTest, ContainsPointInside) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_TRUE(poly.contains(Point2d(1.0, 1.0)));
}

TEST(PolygonTest, ContainsPointOutside) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_FALSE(poly.contains(Point2d(3.0, 3.0)));
}

TEST(PolygonTest, ContainsPointOnVertex) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_TRUE(poly.contains(Point2d(0.0, 0.0)));
}

TEST(PolygonTest, ContainsTrianglePointInside) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}});
  EXPECT_TRUE(poly.contains(Point2d(0.5, 0.5)));
  EXPECT_FALSE(poly.contains(Point2d(1.5, 1.5)));
}

// -----------------------------------------------------------------------
// is_simple
// -----------------------------------------------------------------------
TEST(PolygonTest, IsSimpleTriangle) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_TRUE(poly.is_simple());
}

TEST(PolygonTest, IsSimpleQuad) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_TRUE(poly.is_simple());
}

TEST(PolygonTest, IsNotSimpleCrossing) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}, {2.0, 0.0}});
  EXPECT_FALSE(poly.is_simple());
}

// -----------------------------------------------------------------------
// Perimeter
// -----------------------------------------------------------------------
TEST(PolygonTest, PerimeterTriangle) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_DOUBLE_EQ(poly.perimeter(), 1.0 + 1.0 + std::sqrt(2.0));
}

TEST(PolygonTest, PerimeterSquare) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  EXPECT_DOUBLE_EQ(poly.perimeter(), 8.0);
}

// -----------------------------------------------------------------------
// Centroid
// -----------------------------------------------------------------------
TEST(PolygonTest, CentroidTriangle) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}});
  auto c = poly.centroid();
  EXPECT_NEAR(c.x(), 2.0 / 3.0, 1e-10);
  EXPECT_NEAR(c.y(), 2.0 / 3.0, 1e-10);
}

TEST(PolygonTest, CentroidSquare) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}});
  auto c = poly.centroid();
  EXPECT_EQ(c, Point2d(1.0, 1.0));
}

// -----------------------------------------------------------------------
// BBox
// -----------------------------------------------------------------------
TEST(PolygonTest, BBox) {
  Polygon2d poly(std::vector<Point2d>{{1.0, 2.0}, {5.0, 6.0}, {3.0, 4.0}});
  auto bb = poly.bbox();
  EXPECT_EQ(bb.min(), Point2d(1.0, 2.0));
  EXPECT_EQ(bb.max(), Point2d(5.0, 6.0));
}

// -----------------------------------------------------------------------
// Edge
// -----------------------------------------------------------------------
TEST(PolygonTest, EdgeAccess) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  auto e0 = poly.edge(0);
  EXPECT_EQ(e0.a(), Point2d(0.0, 0.0));
  EXPECT_EQ(e0.b(), Point2d(1.0, 0.0));
  auto e2 = poly.edge(2);
  EXPECT_EQ(e2.a(), Point2d(0.0, 1.0));
  EXPECT_EQ(e2.b(), Point2d(0.0, 0.0));
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(PolygonTest, Equality) {
  Polygon2d a(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  Polygon2d b(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_EQ(a, b);
}

TEST(PolygonTest, Inequality) {
  Polygon2d a(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  Polygon2d b(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}});
  EXPECT_NE(a, b);
}

// -----------------------------------------------------------------------
// Edge cases
// -----------------------------------------------------------------------
TEST(PolygonTest, EmptyPolygon) {
  Polygon2d poly;
  EXPECT_EQ(poly.size(), 0u);
  EXPECT_FALSE(poly.is_simple());
  EXPECT_FALSE(poly.is_convex());
}

TEST(PolygonTest, SinglePoint) {
  Polygon2d poly(std::vector<Point2d>{{1.0, 1.0}});
  EXPECT_EQ(poly.area(), 0.0);
  EXPECT_EQ(poly.perimeter(), 0.0);
}

TEST(PolygonTest, TwoPoints) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 1.0}});
  EXPECT_EQ(poly.area(), 0.0);
}
