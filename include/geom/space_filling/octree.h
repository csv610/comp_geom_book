#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <geom/core/concepts.h>

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <memory>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
class Octree {
public:
  struct Node {
    BBox<T, 3> bbox;
    std::vector<Point<T, 3>> points;
    std::unique_ptr<Node> children[8];
    bool leaf = true;

    Node() = default;
    explicit Node(const BBox<T, 3>& bb) noexcept : bbox(bb) {}
  };

  Octree() = default;

  void build(std::span<const Point<T, 3>> points, size_t capacity = 1) {
    root_ = std::make_unique<Node>();
    capacity_ = capacity;
    if (points.empty()) return;
    root_->bbox = BBox<T, 3>(points);
    root_->points.assign(points.begin(), points.end());
    subdivide(root_.get());
  }

  bool insert(const Point<T, 3>& p) {
    if (!root_) {
      root_ = std::make_unique<Node>(BBox<T, 3>(p));
      root_->points.push_back(p);
      return true;
    }
    root_->bbox.extend(p);
    return insert_into(root_.get(), p);
  }

  [[nodiscard]] std::vector<Point<T, 3>> query(const BBox<T, 3>& region) const {
    std::vector<Point<T, 3>> result;
    if (root_) query_node(root_.get(), region, result);
    return result;
  }

  [[nodiscard]] std::vector<Point<T, 3>> query(const Point<T, 3>& center, T radius) const {
    BBox<T, 3> region(
        center - Point<T, 3>(radius, radius, radius),
        center + Point<T, 3>(radius, radius, radius));
    auto candidates = query(region);
    T r2 = radius * radius;
    std::erase_if(candidates, [&](const Point<T, 3>& p) {
      return center.squared_distance(p) > r2;
    });
    return candidates;
  }

  [[nodiscard]] const Node* root() const noexcept { return root_.get(); }

private:
  std::unique_ptr<Node> root_;
  size_t capacity_ = 1;

  static int child_index(const Point<T, 3>& p, const Point<T, 3>& center) noexcept {
    int idx = 0;
    if (p.x() >= center.x()) idx |= 1;
    if (p.y() >= center.y()) idx |= 2;
    if (p.z() >= center.z()) idx |= 4;
    return idx;
  }

  void subdivide(Node* node) {
    if (node->points.size() <= capacity_) return;
    if (node->bbox.volume() <= T{0}) return;

    auto center = node->bbox.center();

    for (int i = 0; i < 8; ++i) {
      Point<T, 3> cmin, cmax;
      cmin.x() = (i & 1) ? center.x() : node->bbox.min().x();
      cmax.x() = (i & 1) ? node->bbox.max().x() : center.x();
      cmin.y() = (i & 2) ? center.y() : node->bbox.min().y();
      cmax.y() = (i & 2) ? node->bbox.max().y() : center.y();
      cmin.z() = (i & 4) ? center.z() : node->bbox.min().z();
      cmax.z() = (i & 4) ? node->bbox.max().z() : center.z();
      node->children[i] = std::make_unique<Node>(BBox<T, 3>(cmin, cmax));
    }

    for (const auto& p : node->points) {
      int ci = child_index(p, center);
      node->children[ci]->points.push_back(p);
    }

    node->points.clear();
    node->points.shrink_to_fit();
    node->leaf = false;

    for (int i = 0; i < 8; ++i)
      subdivide(node->children[i].get());
  }

  bool insert_into(Node* node, const Point<T, 3>& p) {
    if (!node->bbox.contains(p)) return false;

    if (node->leaf) {
      node->points.push_back(p);
      if (node->points.size() > capacity_ && node->bbox.volume() > T{0})
        subdivide(node);
      return true;
    }

    auto center = node->bbox.center();
    int ci = child_index(p, center);
    if (node->children[ci])
      return insert_into(node->children[ci].get(), p);

    node->points.push_back(p);
    return true;
  }

  void query_node(const Node* node, const BBox<T, 3>& region,
                  std::vector<Point<T, 3>>& result) const {
    if (!node || !node->bbox.intersects(region)) return;

    if (node->leaf) {
      for (const auto& p : node->points)
        if (region.contains(p))
          result.push_back(p);
      return;
    }

    for (int i = 0; i < 8; ++i)
      if (node->children[i])
        query_node(node->children[i].get(), region, result);
  }
};

} // namespace geom
