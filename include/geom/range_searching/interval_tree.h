#pragma once

#include <geom/core/concepts.h>
#include <algorithm>
#include <memory>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace geom {

template <scalar T>
class IntervalTree {
  struct Node {
    T midpoint;
    std::vector<std::pair<T, T>> intervals;
    std::unique_ptr<Node> left;
    std::unique_ptr<Node> right;
  };

  std::unique_ptr<Node> root_;
  std::vector<std::pair<T, T>> items_;

  static auto build(std::span<std::pair<T, T>> intervals)
      -> std::unique_ptr<Node> {
    if (intervals.empty()) return nullptr;

    auto mid = intervals.begin() + intervals.size() / 2;
    std::ranges::nth_element(intervals, mid, [](const auto& a, const auto& b) {
      return (a.first + a.second) / 2 < (b.first + b.second) / 2;
    });

    T mp = (mid->first + mid->second) / T{2};
    auto node = std::make_unique<Node>();
    node->midpoint = mp;

    std::vector<std::pair<T, T>> left_ivs, right_ivs;
    for (const auto& iv : intervals) {
      if (iv.second < mp)
        left_ivs.push_back(iv);
      else if (iv.first > mp)
        right_ivs.push_back(iv);
      else
        node->intervals.push_back(iv);
    }

    std::ranges::sort(node->intervals, {},
                      [](const auto& p) { return p.first; });

    node->left = build(left_ivs);
    node->right = build(right_ivs);

    return node;
  }

  static void query_point(const Node* node, T pt,
                          std::vector<std::pair<T, T>>& out) {
    if (!node) return;
    for (const auto& [l, r] : node->intervals) {
      if (l > pt) break;
      if (pt <= r) out.emplace_back(l, r);
    }
    if (pt < node->midpoint)
      query_point(node->left.get(), pt, out);
    else
      query_point(node->right.get(), pt, out);
  }

  static void query_range(const Node* node, T start, T end,
                          std::vector<std::pair<T, T>>& out) {
    if (!node) return;

    for (const auto& iv : node->intervals) {
      if (iv.first > end) break;
      if (iv.second >= start) out.push_back(iv);
    }

    if (end < node->midpoint) {
      query_range(node->left.get(), start, end, out);
    } else if (start > node->midpoint) {
      query_range(node->right.get(), start, end, out);
    } else {
      query_range(node->left.get(), start, end, out);
      query_range(node->right.get(), start, end, out);
    }
  }

  void rebuild() {
    if (items_.empty()) {
      root_.reset();
      return;
    }
    auto copy = items_;
    root_ = build(std::span<std::pair<T, T>>(copy));
  }

public:
  IntervalTree() = default;

  explicit IntervalTree(std::span<const std::pair<T, T>> intervals)
      : items_(intervals.begin(), intervals.end()) {
    rebuild();
  }

  void insert(T start, T end) {
    items_.emplace_back(start, end);
    rebuild();
  }

  [[nodiscard]] auto query(T point) const
      -> std::vector<std::pair<T, T>> {
    std::vector<std::pair<T, T>> result;
    query_point(root_.get(), point, result);
    return result;
  }

  [[nodiscard]] auto query(T start, T end) const
      -> std::vector<std::pair<T, T>> {
    std::vector<std::pair<T, T>> result;
    query_range(root_.get(), start, end, result);
    return result;
  }
};

} // namespace geom
