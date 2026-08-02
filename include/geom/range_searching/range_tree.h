#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <algorithm>
#include <memory>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
class RangeTree {
  struct SecondaryEntry {
    T y;
    Point<T, 2> point;
  };

  struct PrimaryNode {
    Point<T, 2> point;
    std::unique_ptr<PrimaryNode> left;
    std::unique_ptr<PrimaryNode> right;
    std::vector<SecondaryEntry> secondary;
  };

  std::unique_ptr<PrimaryNode> root_;

  static auto build(std::span<const Point<T, 2>> pts)
      -> std::unique_ptr<PrimaryNode> {
    if (pts.empty()) return nullptr;

    size_t mid = pts.size() / 2;
    auto node = std::make_unique<PrimaryNode>();
    node->point = pts[mid];
    node->left = build(pts.subspan(0, mid));
    node->right = build(pts.subspan(mid + 1));

    node->secondary.reserve(pts.size());
    for (const auto& p : pts)
      node->secondary.push_back({p.y(), p});
    std::ranges::sort(node->secondary, {},
                      [](const SecondaryEntry& e) { return e.y; });

    return node;
  }

  static void collect(const PrimaryNode* node, T y1, T y2,
                      std::vector<Point<T, 2>>& out) {
    if (!node) return;
    const auto& sec = node->secondary;
    auto it = std::ranges::lower_bound(sec, y1, {}, &SecondaryEntry::y);
    auto end = std::ranges::upper_bound(sec, y2, {}, &SecondaryEntry::y);
    for (; it != end; ++it)
      out.push_back(it->point);
  }

  static void walk_left(const PrimaryNode* node, T x1, T y1, T y2,
                        std::vector<Point<T, 2>>& out) {
    if (!node) return;
    if (x1 <= node->point.x()) {
      if (node->point.y() >= y1 && node->point.y() <= y2)
        out.push_back(node->point);
      collect(node->right.get(), y1, y2, out);
      walk_left(node->left.get(), x1, y1, y2, out);
    } else {
      walk_left(node->right.get(), x1, y1, y2, out);
    }
  }

  static void walk_right(const PrimaryNode* node, T x2, T y1, T y2,
                         std::vector<Point<T, 2>>& out) {
    if (!node) return;
    if (x2 >= node->point.x()) {
      if (node->point.y() >= y1 && node->point.y() <= y2)
        out.push_back(node->point);
      collect(node->left.get(), y1, y2, out);
      walk_right(node->right.get(), x2, y1, y2, out);
    } else {
      walk_right(node->left.get(), x2, y1, y2, out);
    }
  }

  static void query(const PrimaryNode* node, T x1, T x2, T y1, T y2,
                    std::vector<Point<T, 2>>& out) {
    if (!node) return;

    if (x2 < node->point.x()) {
      query(node->left.get(), x1, x2, y1, y2, out);
    } else if (x1 > node->point.x()) {
      query(node->right.get(), x1, x2, y1, y2, out);
    } else {
      if (node->point.y() >= y1 && node->point.y() <= y2)
        out.push_back(node->point);
      walk_left(node->left.get(), x1, y1, y2, out);
      walk_right(node->right.get(), x2, y1, y2, out);
    }
  }

public:
  explicit RangeTree(std::span<const Point<T, 2>> points) {
    std::vector<Point<T, 2>> sorted(points.begin(), points.end());
    std::ranges::sort(sorted, {},
                      [](const Point<T, 2>& p) { return p.x(); });
    root_ = build(std::span<const Point<T, 2>>(sorted));
  }

  [[nodiscard]] auto query(const BBox<T, 2>& box) const
      -> std::vector<Point<T, 2>> {
    std::vector<Point<T, 2>> result;
    query(root_.get(), box.min().x(), box.max().x(),
          box.min().y(), box.max().y(), result);
    return result;
  }
};

} // namespace geom
