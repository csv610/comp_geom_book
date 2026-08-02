#include <geom/core/point.h>
#include <gtest/gtest.h>
#include <format>
#include <unordered_set>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(PointTest, DefaultConstruction) {
  Point2d p;
  EXPECT_EQ(p.x(), 0.0);
  EXPECT_EQ(p.y(), 0.0);
}

TEST(PointTest, ValueConstruction) {
  Point2d p(3.0);
  EXPECT_EQ(p.x(), 3.0);
  EXPECT_EQ(p.y(), 3.0);
}

TEST(PointTest, InitializerList) {
  Point2d p{1.0, 2.0};
  EXPECT_EQ(p.x(), 1.0);
  EXPECT_EQ(p.y(), 2.0);
}

TEST(PointTest, VariadicConstruction) {
  Point2d p(4.0, 5.0);
  EXPECT_EQ(p[0], 4.0);
  EXPECT_EQ(p[1], 5.0);
}

TEST(PointTest, ThrowsOnWrongInitListSize) {
  EXPECT_THROW((Point2d{1.0, 2.0, 3.0}), std::invalid_argument);
}

TEST(PointTest, Point3Construction) {
  Point3d p(1.0, 2.0, 3.0);
  EXPECT_EQ(p.z(), 3.0);
}

// -----------------------------------------------------------------------
// Arithmetic
// -----------------------------------------------------------------------
TEST(PointTest, Addition) {
  Point2d a{1.0, 2.0};
  Point2d b{3.0, 4.0};
  auto c = a + b;
  EXPECT_EQ(c.x(), 4.0);
  EXPECT_EQ(c.y(), 6.0);
}

TEST(PointTest, Subtraction) {
  Point2d a{5.0, 7.0};
  Point2d b{2.0, 3.0};
  auto c = a - b;
  EXPECT_EQ(c.x(), 3.0);
  EXPECT_EQ(c.y(), 4.0);
}

TEST(PointTest, ScalarMultiplication) {
  Point2d p{1.0, 2.0};
  auto r = p * 3.0;
  EXPECT_EQ(r.x(), 3.0);
  EXPECT_EQ(r.y(), 6.0);
}

TEST(PointTest, ScalarMultiplicationLeft) {
  Point2d p{1.0, 2.0};
  auto r = 3.0 * p;
  EXPECT_EQ(r.x(), 3.0);
  EXPECT_EQ(r.y(), 6.0);
}

TEST(PointTest, ScalarDivision) {
  Point2d p{4.0, 8.0};
  auto r = p / 2.0;
  EXPECT_EQ(r.x(), 2.0);
  EXPECT_EQ(r.y(), 4.0);
}

TEST(PointTest, UnaryMinus) {
  Point2d p{1.0, -2.0};
  auto r = -p;
  EXPECT_EQ(r.x(), -1.0);
  EXPECT_EQ(r.y(), 2.0);
}

TEST(PointTest, CompoundAdd) {
  Point2d a{1.0, 2.0};
  a += Point2d{3.0, 4.0};
  EXPECT_EQ(a.x(), 4.0);
  EXPECT_EQ(a.y(), 6.0);
}

TEST(PointTest, CompoundSub) {
  Point2d a{5.0, 7.0};
  a -= Point2d{2.0, 3.0};
  EXPECT_EQ(a.x(), 3.0);
  EXPECT_EQ(a.y(), 4.0);
}

TEST(PointTest, CompoundMul) {
  Point2d p{1.0, 2.0};
  p *= 3.0;
  EXPECT_EQ(p.x(), 3.0);
  EXPECT_EQ(p.y(), 6.0);
}

TEST(PointTest, CompoundDiv) {
  Point2d p{4.0, 8.0};
  p /= 2.0;
  EXPECT_EQ(p.x(), 2.0);
  EXPECT_EQ(p.y(), 4.0);
}

// -----------------------------------------------------------------------
// Dot / Cross
// -----------------------------------------------------------------------
TEST(PointTest, DotProduct) {
  Point2d a{1.0, 2.0};
  Point2d b{3.0, 4.0};
  EXPECT_EQ(a.dot(b), 11.0);
}

TEST(PointTest, CrossProduct2D) {
  Point2d a{1.0, 0.0};
  Point2d b{0.0, 1.0};
  EXPECT_EQ(cross(a, b), 1.0);
}

TEST(PointTest, CrossProduct2DAnti) {
  Point2d a{0.0, 1.0};
  Point2d b{1.0, 0.0};
  EXPECT_EQ(cross(a, b), -1.0);
}

TEST(PointTest, CrossProduct3D) {
  Point3d a{1.0, 0.0, 0.0};
  Point3d b{0.0, 1.0, 0.0};
  auto c = cross(a, b);
  EXPECT_EQ(c.x(), 0.0);
  EXPECT_EQ(c.y(), 0.0);
  EXPECT_EQ(c.z(), 1.0);
}

// -----------------------------------------------------------------------
// Norm / Distance
// -----------------------------------------------------------------------
TEST(PointTest, SquaredNorm) {
  Point2d p{3.0, 4.0};
  EXPECT_EQ(p.squared_norm(), 25.0);
}

TEST(PointTest, Norm) {
  Point2d p{3.0, 4.0};
  EXPECT_DOUBLE_EQ(p.norm(), 5.0);
}

TEST(PointTest, Distance) {
  Point2d a{0.0, 0.0};
  Point2d b{3.0, 4.0};
  EXPECT_DOUBLE_EQ(a.distance(b), 5.0);
}

TEST(PointTest, SquaredDistance) {
  Point2d a{0.0, 0.0};
  Point2d b{3.0, 4.0};
  EXPECT_EQ(a.squared_distance(b), 25.0);
}

// -----------------------------------------------------------------------
// Orientation
// -----------------------------------------------------------------------
TEST(PointTest, OrientationCCW) {
  Point2d a{0.0, 0.0}, b{1.0, 0.0}, c{0.0, 1.0};
  EXPECT_GT(orientation(a, b, c), 0.0);
}

TEST(PointTest, OrientationCW) {
  Point2d a{0.0, 0.0}, b{0.0, 1.0}, c{1.0, 0.0};
  EXPECT_LT(orientation(a, b, c), 0.0);
}

TEST(PointTest, OrientationCollinear) {
  Point2d a{0.0, 0.0}, b{1.0, 1.0}, c{2.0, 2.0};
  EXPECT_EQ(orientation(a, b, c), 0.0);
}

TEST(PointTest, Orientation3D) {
  Point3d a{0.0, 0.0, 0.0}, b{1.0, 0.0, 0.0};
  Point3d c{0.0, 1.0, 0.0}, d{0.0, 0.0, 1.0};
  EXPECT_GT(orientation(a, b, c, d), 0.0);
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(PointTest, Equality) {
  Point2d a{1.0, 2.0};
  Point2d b{1.0, 2.0};
  EXPECT_EQ(a, b);
}

TEST(PointTest, Inequality) {
  Point2d a{1.0, 2.0};
  Point2d b{1.0, 3.0};
  EXPECT_NE(a, b);
}

TEST(PointTest, LessThan) {
  Point2d a{1.0, 2.0};
  Point2d b{2.0, 1.0};
  EXPECT_LT(a, b);
}

// -----------------------------------------------------------------------
// Conversion
// -----------------------------------------------------------------------
TEST(PointTest, ConversionToDifferentType) {
  Point2d a{1.5, 2.7};
  auto b = static_cast<Point2i>(a);
  EXPECT_EQ(b.x(), 1);
  EXPECT_EQ(b.y(), 2);
}

// -----------------------------------------------------------------------
// Hash
// -----------------------------------------------------------------------
TEST(PointTest, Hashable) {
  std::unordered_set<Point2i> s;
  s.insert(Point2i{1, 2});
  s.insert(Point2i{1, 2});
  EXPECT_EQ(s.size(), 1u);
  s.insert(Point2i{3, 4});
  EXPECT_EQ(s.size(), 2u);
}

// -----------------------------------------------------------------------
// Integer point operations
// -----------------------------------------------------------------------
TEST(PointTest, IntegerPoint) {
  Point2i p{1, 2};
  Point2i q{3, 4};
  EXPECT_EQ(p.dot(q), 11);
  EXPECT_EQ(cross(p, q), -2);
  EXPECT_EQ(p.squared_norm(), 5);
}

// -----------------------------------------------------------------------
// Span / iteration
// -----------------------------------------------------------------------
TEST(PointTest, Iteration) {
  Point2d p{3.0, 4.0};
  double sum = 0.0;
  for (auto v : p) sum += v;
  EXPECT_DOUBLE_EQ(sum, 7.0);
}

TEST(PointTest, AsSpan) {
  Point2d p{1.0, 2.0};
  auto s = p.as_span();
  EXPECT_EQ(s.size(), 2u);
  EXPECT_EQ(s[0], 1.0);
}

// -----------------------------------------------------------------------
// Formatting
// -----------------------------------------------------------------------
TEST(PointTest, Format) {
  Point2d p{1.5, 2.5};
  std::string s = std::format("{}", p);
  EXPECT_EQ(s, "(1.5, 2.5)");
}

TEST(PointTest, Format3D) {
  Point3d p{1.5, 2.5, 3.5};
  std::string s = std::format("{}", p);
  EXPECT_EQ(s, "(1.5, 2.5, 3.5)");
}

// -----------------------------------------------------------------------
// Edge cases
// -----------------------------------------------------------------------
TEST(PointTest, ZeroSized) {
  Point2d p{};
  EXPECT_EQ(p.norm(), 0.0);
}

TEST(PointTest, NegativeCoordinates) {
  Point2d p{-3.0, -4.0};
  EXPECT_EQ(p.squared_norm(), 25.0);
}
