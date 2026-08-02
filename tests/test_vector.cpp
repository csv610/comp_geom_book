#include <geom/core/vector.h>
#include <gtest/gtest.h>
#include <format>

using namespace geom;

// -----------------------------------------------------------------------
// Construction
// -----------------------------------------------------------------------
TEST(VectorTest, DefaultConstruction) {
  Vector2d v;
  EXPECT_EQ(v.x(), 0.0);
  EXPECT_EQ(v.y(), 0.0);
}

TEST(VectorTest, InitializerList) {
  Vector2d v{1.0, 2.0};
  EXPECT_EQ(v.x(), 1.0);
  EXPECT_EQ(v.y(), 2.0);
}

TEST(VectorTest, VariadicConstruction) {
  Vector2d v(3.0, 4.0);
  EXPECT_EQ(v[0], 3.0);
  EXPECT_EQ(v[1], 4.0);
}

TEST(VectorTest, ThrowsOnWrongInitListSize) {
  EXPECT_THROW((Vector2d{1.0, 2.0, 3.0}), std::invalid_argument);
}

TEST(VectorTest, FromPointToPoint) {
  Point2d a{1.0, 2.0}, b{4.0, 6.0};
  Vector2d v(a, b);
  EXPECT_EQ(v.x(), 3.0);
  EXPECT_EQ(v.y(), 4.0);
}

TEST(VectorTest, FromPoint) {
  Point2d p{3.0, 4.0};
  Vector2d v(p);
  EXPECT_EQ(v.x(), 3.0);
  EXPECT_EQ(v.y(), 4.0);
}

TEST(VectorTest, StaticZero) {
  auto v = Vector2d::zero();
  EXPECT_EQ(v.x(), 0.0);
  EXPECT_EQ(v.y(), 0.0);
}

TEST(VectorTest, StaticUnitX) {
  auto v = Vector2d::unit_x();
  EXPECT_EQ(v.x(), 1.0);
  EXPECT_EQ(v.y(), 0.0);
}

TEST(VectorTest, StaticUnitY) {
  auto v = Vector2d::unit_y();
  EXPECT_EQ(v.x(), 0.0);
  EXPECT_EQ(v.y(), 1.0);
}

TEST(VectorTest, StaticUnitZ) {
  auto v = Vector3d::unit_z();
  EXPECT_EQ(v.x(), 0.0);
  EXPECT_EQ(v.y(), 0.0);
  EXPECT_EQ(v.z(), 1.0);
}

// -----------------------------------------------------------------------
// Arithmetic
// -----------------------------------------------------------------------
TEST(VectorTest, Addition) {
  Vector2d a{1.0, 2.0}, b{3.0, 4.0};
  auto c = a + b;
  EXPECT_EQ(c.x(), 4.0);
  EXPECT_EQ(c.y(), 6.0);
}

TEST(VectorTest, Subtraction) {
  Vector2d a{5.0, 7.0}, b{2.0, 3.0};
  auto c = a - b;
  EXPECT_EQ(c.x(), 3.0);
  EXPECT_EQ(c.y(), 4.0);
}

TEST(VectorTest, ScalarMultiplication) {
  Vector2d v{1.0, 2.0};
  auto r = v * 3.0;
  EXPECT_EQ(r.x(), 3.0);
  EXPECT_EQ(r.y(), 6.0);
}

TEST(VectorTest, ScalarMultiplicationLeft) {
  Vector2d v{1.0, 2.0};
  auto r = 3.0 * v;
  EXPECT_EQ(r.x(), 3.0);
  EXPECT_EQ(r.y(), 6.0);
}

TEST(VectorTest, ScalarDivision) {
  Vector2d v{6.0, 8.0};
  auto r = v / 2.0;
  EXPECT_EQ(r.x(), 3.0);
  EXPECT_EQ(r.y(), 4.0);
}

TEST(VectorTest, UnaryMinus) {
  Vector2d v{1.0, -2.0};
  auto r = -v;
  EXPECT_EQ(r.x(), -1.0);
  EXPECT_EQ(r.y(), 2.0);
}

// -----------------------------------------------------------------------
// Dot / Cross
// -----------------------------------------------------------------------
TEST(VectorTest, DotProduct) {
  Vector2d a{1.0, 2.0}, b{3.0, 4.0};
  EXPECT_EQ(a.dot(b), 11.0);
}

TEST(VectorTest, CrossProduct2D) {
  Vector2d a{1.0, 0.0}, b{0.0, 1.0};
  EXPECT_EQ(cross(a, b), 1.0);
}

TEST(VectorTest, CrossProduct3D) {
  Vector3d a{1.0, 0.0, 0.0}, b{0.0, 1.0, 0.0};
  auto c = cross(a, b);
  EXPECT_EQ(c.x(), 0.0);
  EXPECT_EQ(c.y(), 0.0);
  EXPECT_EQ(c.z(), 1.0);
}

TEST(VectorTest, TripleProduct) {
  Vector3d a{1.0, 0.0, 0.0}, b{0.0, 1.0, 0.0}, c{0.0, 0.0, 1.0};
  EXPECT_EQ(triple_product(a, b, c), 1.0);
}

// -----------------------------------------------------------------------
// Norm
// -----------------------------------------------------------------------
TEST(VectorTest, SquaredNorm) {
  Vector2d v{3.0, 4.0};
  EXPECT_EQ(v.squared_norm(), 25.0);
}

TEST(VectorTest, Norm) {
  Vector2d v{3.0, 4.0};
  EXPECT_DOUBLE_EQ(v.norm(), 5.0);
}

// -----------------------------------------------------------------------
// Normalized
// -----------------------------------------------------------------------
TEST(VectorTest, Normalized) {
  Vector2d v{3.0, 4.0};
  auto u = v.normalized();
  EXPECT_NEAR(u.norm(), 1.0, 1e-10);
  EXPECT_NEAR(u.x(), 0.6, 1e-10);
  EXPECT_NEAR(u.y(), 0.8, 1e-10);
}

TEST(VectorTest, NormalizedZero) {
  Vector2d v{0.0, 0.0};
  auto u = v.normalized();
  EXPECT_EQ(u.x(), 0.0);
  EXPECT_EQ(u.y(), 0.0);
}

// -----------------------------------------------------------------------
// Projection
// -----------------------------------------------------------------------
TEST(VectorTest, ProjectOnto) {
  Vector2d v{3.0, 4.0}, onto{1.0, 0.0};
  auto p = v.project_onto(onto);
  EXPECT_EQ(p.x(), 3.0);
  EXPECT_EQ(p.y(), 0.0);
}

TEST(VectorTest, ProjectOntoZero) {
  Vector2d v{3.0, 4.0}, onto{0.0, 0.0};
  auto p = v.project_onto(onto);
  EXPECT_EQ(p.x(), 0.0);
  EXPECT_EQ(p.y(), 0.0);
}

// -----------------------------------------------------------------------
// To Point
// -----------------------------------------------------------------------
TEST(VectorTest, ToPoint) {
  Vector2d v{1.0, 2.0};
  auto p = v.to_point();
  EXPECT_EQ(p.x(), 1.0);
  EXPECT_EQ(p.y(), 2.0);
}

// -----------------------------------------------------------------------
// Comparison
// -----------------------------------------------------------------------
TEST(VectorTest, Equality) {
  Vector2d a{1.0, 2.0}, b{1.0, 2.0};
  EXPECT_EQ(a, b);
}

TEST(VectorTest, Inequality) {
  Vector2d a{1.0, 2.0}, b{1.0, 3.0};
  EXPECT_NE(a, b);
}

// -----------------------------------------------------------------------
// Formatting
// -----------------------------------------------------------------------
TEST(VectorTest, Format) {
  Vector2d v{1.5, 2.5};
  std::string s = std::format("{}", v);
  EXPECT_EQ(s, "<1.5, 2.5>");
}

// -----------------------------------------------------------------------
// Integer vector operations
// -----------------------------------------------------------------------
TEST(VectorTest, IntegerVector) {
  Vector<int, 2> v{3, 4};
  EXPECT_EQ(v.squared_norm(), 25);
  EXPECT_EQ(v.dot(Vector<int, 2>{1, 0}), 3);
  EXPECT_EQ(cross(Vector<int, 2>{1, 0}, Vector<int, 2>{0, 1}), 1);
}

// -----------------------------------------------------------------------
// 3D vector functions
// -----------------------------------------------------------------------
TEST(VectorTest, Vector3Arithmetic) {
  Vector3d a{1.0, 2.0, 3.0}, b{4.0, 5.0, 6.0};
  auto c = a + b;
  EXPECT_EQ(c.x(), 5.0);
  EXPECT_EQ(c.z(), 9.0);
}

TEST(VectorTest, Vector3Norm) {
  Vector3d v{1.0, 2.0, 2.0};
  EXPECT_DOUBLE_EQ(v.norm(), 3.0);
}
