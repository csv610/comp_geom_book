#include <geom/range_searching/kd_tree.h>
#include <gtest/gtest.h>
#include <vector>
#include <random>

using namespace geom;

// -----------------------------------------------------------------------
// Build on empty / single / small sets
// -----------------------------------------------------------------------
TEST(KDTreeTest, EmptyTree) {
  KDTree<double, 2> tree({});
  EXPECT_FALSE(tree.nearest_neighbor({0.0, 0.0}).has_value());
  EXPECT_TRUE(tree.k_nearest_neighbors({0.0, 0.0}, 3).empty());
  EXPECT_TRUE(tree.range_search(BBox2d({0.0, 0.0}, {1.0, 1.0})).empty());
}

TEST(KDTreeTest, SinglePoint) {
  KDTree<double, 2> tree(std::vector<Point2d>{{3.0, 4.0}});
  auto nn = tree.nearest_neighbor({0.0, 0.0});
  ASSERT_TRUE(nn.has_value());
  EXPECT_EQ(*nn, Point2d(3.0, 4.0));
}

// -----------------------------------------------------------------------
// Nearest neighbor
// -----------------------------------------------------------------------
TEST(KDTreeTest, NearestNeighborExact) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}};
  KDTree<double, 2> tree(pts);
  auto nn = tree.nearest_neighbor({0.0, 0.0});
  ASSERT_TRUE(nn.has_value());
  EXPECT_EQ(*nn, Point2d(0.0, 0.0));
}

TEST(KDTreeTest, NearestNeighborClose) {
  std::vector<Point2d> pts{{10.0, 10.0}, {1.0, 0.0}, {0.0, 1.0}};
  KDTree<double, 2> tree(pts);
  auto nn = tree.nearest_neighbor({0.9, 0.1});
  ASSERT_TRUE(nn.has_value());
  EXPECT_EQ(*nn, Point2d(1.0, 0.0));
}

// -----------------------------------------------------------------------
// k-nearest neighbors
// -----------------------------------------------------------------------
TEST(KDTreeTest, KNearestNeighbors) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}, {2.0, 2.0}};
  KDTree<double, 2> tree(pts);
  auto knn = tree.k_nearest_neighbors({0.0, 0.0}, 3);
  ASSERT_EQ(knn.size(), 3u);
  EXPECT_EQ(knn[0], Point2d(0.0, 0.0));
}

TEST(KDTreeTest, KNearestNeighborsMoreThanPoints) {
  std::vector<Point2d> pts{{1.0, 0.0}, {0.0, 1.0}};
  KDTree<double, 2> tree(pts);
  auto knn = tree.k_nearest_neighbors({0.0, 0.0}, 5);
  EXPECT_EQ(knn.size(), 2u);
}

TEST(KDTreeTest, KNearestNeighborsKZero) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}};
  KDTree<double, 2> tree(pts);
  EXPECT_TRUE(tree.k_nearest_neighbors({0.0, 0.0}, 0).empty());
}

// -----------------------------------------------------------------------
// Range search
// -----------------------------------------------------------------------
TEST(KDTreeTest, RangeSearch) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0},
                           {1.0, 1.0}, {5.0, 5.0}};
  KDTree<double, 2> tree(pts);
  BBox2d box({-0.5, -0.5}, {1.5, 1.5});
  auto result = tree.range_search(box);
  EXPECT_EQ(result.size(), 4u);
}

TEST(KDTreeTest, RangeSearchEmpty) {
  std::vector<Point2d> pts{{0.0, 0.0}, {1.0, 1.0}};
  KDTree<double, 2> tree(pts);
  BBox2d box({10.0, 10.0}, {20.0, 20.0});
  EXPECT_TRUE(tree.range_search(box).empty());
}

// -----------------------------------------------------------------------
// Brute-force verification on random points
// -----------------------------------------------------------------------
TEST(KDTreeTest, BruteForceVerify) {
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(-100.0, 100.0);
  std::vector<Point2d> pts;
  pts.reserve(200);
  for (int i = 0; i < 200; ++i)
    pts.push_back({dist(rng), dist(rng)});

  KDTree<double, 2> tree(pts);
  Point2d query = {dist(rng), dist(rng)};

  auto tree_nn = tree.nearest_neighbor(query);
  ASSERT_TRUE(tree_nn.has_value());

  double best_d = std::numeric_limits<double>::max();
  Point2d brute_nn;
  for (const auto& p : pts) {
    double d = query.squared_distance(p);
    if (d < best_d) { best_d = d; brute_nn = p; }
  }
  EXPECT_EQ(*tree_nn, brute_nn);
}

// -----------------------------------------------------------------------
// 3D KD-Tree
// -----------------------------------------------------------------------
TEST(KDTreeTest, KDTree3D) {
  std::vector<Point3d> pts{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
  KDTree<double, 3> tree(pts);
  auto nn = tree.nearest_neighbor({0.0, 0.0, 0.0});
  ASSERT_TRUE(nn.has_value());
  EXPECT_EQ(*nn, Point3d(0.0, 0.0, 0.0));
}
