#pragma once

#include <geom/core/point.h>
#include <geom/range_searching/kd_tree.h>
#include <memory>
#include <optional>
#include <vector>

namespace geom {

template <scalar T, size_t Dim>
  requires(Dim >= 2)
class NearestNeighbor {
  std::vector<Point<T, Dim>> points_;
  mutable std::unique_ptr<KDTree<T, Dim>> tree_;
  mutable bool dirty_ = true;

  void rebuild() const {
    if (!dirty_) return;
    if (points_.empty()) {
      tree_.reset();
    } else {
      tree_ = std::make_unique<KDTree<T, Dim>>(std::span<const Point<T, Dim>>{points_});
    }
    dirty_ = false;
  }

public:
  using value_type = T;
  static constexpr size_t dimension = Dim;

  NearestNeighbor() = default;

  explicit NearestNeighbor(std::span<const Point<T, Dim>> points)
      : points_(points.begin(), points.end()), dirty_(true) {}

  void add_point(const Point<T, Dim>& p) {
    points_.push_back(p);
    dirty_ = true;
  }

  void clear() {
    points_.clear();
    tree_.reset();
    dirty_ = false;
  }

  [[nodiscard]] const std::vector<Point<T, Dim>>& points() const noexcept {
    return points_;
  }

  [[nodiscard]] std::optional<Point<T, Dim>> nearest(
      const Point<T, Dim>& query, T epsilon = T{0}) const {
    rebuild();
    if (!tree_) return std::nullopt;
    return tree_->nearest(query, epsilon);
  }

  [[nodiscard]] std::vector<Point<T, Dim>> k_nearest(
      const Point<T, Dim>& query, size_t k) const {
    rebuild();
    if (!tree_ || k == 0) return {};
    return tree_->k_nearest(query, k);
  }

  [[nodiscard]] std::vector<Point<T, Dim>> radius_search(
      const Point<T, Dim>& query, T radius) const {
    rebuild();
    if (!tree_ || radius < T{0}) return {};
    return tree_->radius_search(query, radius);
  }
};

} // namespace geom
