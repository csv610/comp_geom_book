#include <geom/mesh/triangulation.h>
#include <gtest/gtest.h>

using namespace geom;

// -----------------------------------------------------------------------
// Delaunay triangulation of points
// -----------------------------------------------------------------------
TEST(TriangulationTest, EmptyPoints) {
  Triangulation<double> tri;
  tri.triangulate({});
  EXPECT_TRUE(tri.vertices().empty());
  EXPECT_TRUE(tri.triangles().empty());
}

TEST(TriangulationTest, SinglePoint) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}});
  EXPECT_TRUE(tri.triangles().empty());
}

TEST(TriangulationTest, TwoPoints) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}});
  EXPECT_TRUE(tri.triangles().empty());
}

TEST(TriangulationTest, ThreePoints) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  EXPECT_EQ(tri.triangles().size(), 1u);
}

TEST(TriangulationTest, FourPoints) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0},
                                       {1.0, 1.0}, {0.0, 1.0}});
  EXPECT_EQ(tri.triangles().size(), 2u);
}

TEST(TriangulationTest, TenPoints) {
  std::vector<Point2d> pts;
  for (int i = 0; i < 10; ++i)
    for (int j = 0; j < 10; ++j)
      pts.push_back({static_cast<double>(i), static_cast<double>(j)});

  Triangulation<double> tri;
  tri.triangulate(pts);
  EXPECT_EQ(tri.vertices().size(), 100u);
  EXPECT_GT(tri.triangles().size(), 0u);
  EXPECT_EQ(tri.triangles().size() + tri.vertices().size() - 1, tri.edges().size());
}

// -----------------------------------------------------------------------
// Edges are present after triangulation
// -----------------------------------------------------------------------
TEST(TriangulationTest, EdgesNotEmpty) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0},
                                       {1.0, 1.0}, {0.0, 1.0}});
  EXPECT_FALSE(tri.edges().empty());
}

// -----------------------------------------------------------------------
// Ear-clipping polygon triangulation
// -----------------------------------------------------------------------
TEST(TriangulationTest, TriangulatePolygonTriangle) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}});
  Triangulation<double> tri;
  tri.triangulate_polygon(poly);
  ASSERT_EQ(tri.triangles().size(), 1u);
}

TEST(TriangulationTest, TriangulatePolygonQuad) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0},
                                      {2.0, 2.0}, {0.0, 2.0}});
  Triangulation<double> tri;
  tri.triangulate_polygon(poly);
  EXPECT_EQ(tri.triangles().size(), 2u);
}

TEST(TriangulationTest, TriangulatePolygonPentagon) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {2.0, 0.0}, {3.0, 1.0},
                                      {1.0, 3.0}, {-1.0, 1.0}});
  Triangulation<double> tri;
  tri.triangulate_polygon(poly);
  EXPECT_EQ(tri.triangles().size(), 3u);
}

TEST(TriangulationTest, TriangulatePolygonCW) {
  Polygon2d poly(std::vector<Point2d>{{0.0, 0.0}, {0.0, 2.0},
                                      {2.0, 2.0}, {2.0, 0.0}});
  Triangulation<double> tri;
  tri.triangulate_polygon(poly);
  EXPECT_EQ(tri.triangles().size(), 2u);
}

// -----------------------------------------------------------------------
// Refinement
// -----------------------------------------------------------------------
TEST(TriangulationTest, RefineLargeTriangles) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0},
                                       {1.0, 1.0}, {0.0, 1.0}});
  size_t before = tri.triangles().size();
  tri.refine(0.1);
  EXPECT_GE(tri.triangles().size(), before);
}

TEST(TriangulationTest, RefineZeroArea) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0},
                                       {1.0, 1.0}, {0.0, 1.0}});
  size_t before = tri.triangles().size();
  tri.refine(0.0);
  EXPECT_EQ(tri.triangles().size(), before);
}

// -----------------------------------------------------------------------
// Triangle winding should be CCW
// -----------------------------------------------------------------------
TEST(TriangulationTest, TriangleWindingCCW) {
  Triangulation<double> tri;
  tri.triangulate(std::vector<Point2d>{{0.0, 0.0}, {1.0, 0.0},
                                       {1.0, 1.0}, {0.0, 1.0}});
  for (const auto& t : tri.triangles()) {
    const auto& a = tri.vertices()[t.vertices[0]];
    const auto& b = tri.vertices()[t.vertices[1]];
    const auto& c = tri.vertices()[t.vertices[2]];
    EXPECT_GT(orientation(a, b, c), 0.0)
        << "Triangle winding is not CCW";
  }
}
