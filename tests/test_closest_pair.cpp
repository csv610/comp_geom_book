#include <geom/proximity/closest_pair.h>
#include <gtest/gtest.h>
#include <random>

using namespace geom;

// -----------------------------------------------------------------------
// Small known sets
// -----------------------------------------------------------------------
TEST(ClosestPairTest, TwoPoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {3.0, 4.0}};
  auto [a, b] = closest_pair<double>(pts);
  EXPECT_EQ(a, Point2d(0.0, 0.0));
  EXPECT_EQ(b, Point2d(3.0, 4.0));
}

TEST(ClosestPairTest, ThreePoints) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {10.0, 10.0}};
  auto [a, b] = closest_pair<double>(pts);
  EXPECT_TRUE((a == Point2d(0.0, 0.0) && b == Point2d(1.0, 0.0)) ||
              (a == Point2d(1.0, 0.0) && b == Point2d(0.0, 0.0)));
}

TEST(ClosestPairTest, DegenerateIdentical) {
  std::vector<Point2d> pts{{1.0, 1.0}, {1.0, 1.0}, {2.0, 2.0}};
  auto [a, b] = closest_pair<double>(pts);
  EXPECT_EQ(a.squared_distance(b), 0.0);
}

TEST(ClosestPairTest, AxisAligned) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}};
  auto [a, b] = closest_pair<double>(pts);
  EXPECT_DOUBLE_EQ(a.squared_distance(b), 1.0);
}

TEST(ClosestPairTest, NegativeCoordinates) {
  std::vector<Point2d> pts{{-5.0, -5.0}, {-5.0, -5.1}, {10.0, 10.0}};
  auto [a, b] = closest_pair<double>(pts);
  EXPECT_NEAR(a.squared_distance(b), 0.01, 1e-10);
}

// -----------------------------------------------------------------------
// Brute-force verification
// -----------------------------------------------------------------------
TEST(ClosestPairTest, BruteForceCompareSmall) {
  std::vector<Point2d> pts{{0.0, 0.0}, {3.0, 4.0}, {1.0, 1.0},
                           {5.0, 2.0}, {7.0, 8.0}};
  auto fast = closest_pair<double>(std::span(pts));
  auto brute = closest_pair_bruteforce<double>(std::span(pts));
  EXPECT_DOUBLE_EQ(fast.first.squared_distance(fast.second),
                   brute.first.squared_distance(brute.second));
}

TEST(ClosestPairTest, BruteForceCompareRandom) {
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(-1000.0, 1000.0);
  std::vector<Point2d> pts;
  pts.reserve(100);
  for (int i = 0; i < 100; ++i)
    pts.push_back({dist(rng), dist(rng)});

  auto fast = closest_pair<double>(std::span(pts));
  auto brute = closest_pair_bruteforce<double>(std::span(pts));
  double fast_d = fast.first.squared_distance(fast.second);
  double brute_d = brute.first.squared_distance(brute.second);
  EXPECT_DOUBLE_EQ(fast_d, brute_d);
}

// -----------------------------------------------------------------------
// Closest pair from a strip-like arrangement
// -----------------------------------------------------------------------
TEST(ClosestPairTest, StripTest) {
  std::vector<Point2d> pts;
  for (int i = 0; i < 50; ++i)
    pts.push_back({static_cast<double>(i), 0.0});
  pts.push_back({0.0, 0.01});

  auto [a, b] = closest_pair<double>(pts);
  EXPECT_NEAR(a.squared_distance(b), 0.0001, 1e-8);
}

// -----------------------------------------------------------------------
// Integer point set
// -----------------------------------------------------------------------
TEST(ClosestPairTest, IntegerPoints) {
  std::vector<Point2i> pts{{0, 0}, {5, 5}, {1, 0}, {5, 6}};
  auto [a, b] = closest_pair<int>(pts);
  EXPECT_EQ(a.squared_distance(b), 1);
}
