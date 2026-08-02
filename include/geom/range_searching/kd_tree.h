#pragma once

#include <geom/core/point.h>
#include <geom/core/bbox.h>
#include <algorithm>
#include <limits>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T, size_t Dim>
  requires(Dim >= 2)
class KDTree {
  struct Node {
    Point<T, Dim> point;
    size_t axis;
    size_t left = npos;
    size_t right = npos;
  };

  static constexpr size_t npos = std::numeric_limits<size_t>::max();
  std::vector<Node> nodes_;
  size_t root_ = npos;

  struct Ref { const Point<T, Dim>* ptr; };

  size_t build(std::span<Ref> refs, size_t depth) {
    if (refs.empty()) return npos;
    size_t axis = depth % Dim;
    auto mid = refs.begin() + refs.size() / 2;
    std::ranges::nth_element(refs, mid, [axis](const Ref& a, const Ref& b) {
      return (*a.ptr)[axis] < (*b.ptr)[axis];
    });
    size_t idx = nodes_.size();
    nodes_.push_back({*mid->ptr, axis, npos, npos});
    nodes_[idx].left = build(refs.subspan(0, mid - refs.begin()), depth + 1);
    nodes_[idx].right = build(refs.subspan(mid - refs.begin() + 1), depth + 1);
    return idx;
  }

  void range_search(size_t idx, const BBox<T, Dim>& box,
                    std::vector<Point<T, Dim>>& out) const {
    if (idx == npos) return;
    const auto& node = nodes_[idx];
    if (box.contains(node.point))
      out.push_back(node.point);
    size_t a = node.axis;
    if (box.min()[a] <= node.point[a])
      range_search(node.left, box, out);
    if (box.max()[a] >= node.point[a])
      range_search(node.right, box, out);
  }

  void nearest_search(size_t idx, const Point<T, Dim>& query,
                      T& best_dist, std::optional<Point<T, Dim>>& best) const {
    if (idx == npos) return;
    const auto& node = nodes_[idx];
    T d = query.squared_distance(node.point);
    if (d < best_dist) {
      best_dist = d;
      best = node.point;
    }
    size_t a = node.axis;
    T delta = query[a] - node.point[a];
    size_t near = delta <= 0 ? node.left : node.right;
    size_t far = delta <= 0 ? node.right : node.left;
    nearest_search(near, query, best_dist, best);
    if (delta * delta < best_dist)
      nearest_search(far, query, best_dist, best);
  }

  void k_nearest_search(size_t idx, const Point<T, Dim>& query, size_t k,
                        std::priority_queue<std::pair<T, Point<T, Dim>>>& heap) const {
    if (idx == npos) return;
    const auto& node = nodes_[idx];
    T d = query.squared_distance(node.point);
    if (heap.size() < k || d < heap.top().first) {
      heap.emplace(d, node.point);
      if (heap.size() > k) heap.pop();
    }
    size_t a = node.axis;
    T delta = query[a] - node.point[a];
    size_t near = delta <= 0 ? node.left : node.right;
    size_t far = delta <= 0 ? node.right : node.left;
    k_nearest_search(near, query, k, heap);
    if (heap.size() < k || delta * delta < heap.top().first)
      k_nearest_search(far, query, k, heap);
  }

public:
  explicit KDTree(std::span<const Point<T, Dim>> points) {
    if (points.empty()) return;
    nodes_.reserve(points.size());
    std::vector<Ref> refs(points.size());
    for (size_t i = 0; i < points.size(); ++i)
      refs[i] = {&points[i]};
    root_ = build(refs, 0);
  }

  [[nodiscard]] auto range_search(const BBox<T, Dim>& box) const
      -> std::vector<Point<T, Dim>> {
    std::vector<Point<T, Dim>> result;
    range_search(root_, box, result);
    return result;
  }

  [[nodiscard]] auto nearest_neighbor(const Point<T, Dim>& query) const
      -> std::optional<Point<T, Dim>> {
    if (root_ == npos) return std::nullopt;
    T best_dist = std::numeric_limits<T>::max();
    std::optional<Point<T, Dim>> best;
    nearest_search(root_, query, best_dist, best);
    return best;
  }

  [[nodiscard]] auto k_nearest_neighbors(const Point<T, Dim>& query, size_t k) const
      -> std::vector<Point<T, Dim>> {
    if (k == 0 || root_ == npos) return {};
    std::priority_queue<std::pair<T, Point<T, Dim>>> heap;
    k_nearest_search(root_, query, k, heap);
    std::vector<Point<T, Dim>> result(heap.size());
    for (auto it = result.rbegin(); it != result.rend(); ++it) {
      *it = heap.top().second;
      heap.pop();
    }
    return result;
  }
};

} // namespace geom
