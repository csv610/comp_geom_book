#pragma once

#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <geom/core/polygon.h>
#include <geom/core/bbox.h>
#include <geom/core/concepts.h>
#include <geom/core/vector.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <concepts>
#include <limits>
#include <memory>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace geom {

template <scalar T>
class RTree {
  static constexpr size_t MAX_ENTRIES = 8;
  static constexpr size_t MIN_ENTRIES = 3;

  struct Entry {
    BBox<T, 2> box;
    size_t id;
  };

  struct Node {
    BBox<T, 2> box;
    std::vector<Entry> entries;
    std::array<std::unique_ptr<Node>, 2> children{};
    bool leaf = true;

    Node() = default;
    explicit Node(const BBox<T, 2>& bb) noexcept : box(bb) {}
    explicit Node(std::vector<Entry> es) noexcept
        : entries(std::move(es)), leaf(false) {
      for (const auto& e : entries) box.extend(e.box);
    }
  };

  std::unique_ptr<Node> root_;

  static void pick_seeds(const std::vector<Entry>& es, size_t& s1, size_t& s2) {
    T worst_waste = -std::numeric_limits<T>::max();
    for (size_t i = 0; i < es.size(); ++i) {
      for (size_t j = i + 1; j < es.size(); ++j) {
        BBox<T, 2> combined = es[i].box;
        combined.extend(es[j].box);
        T waste = combined.area() - es[i].box.area() - es[j].box.area();
        if (waste > worst_waste) {
          worst_waste = waste;
          s1 = i; s2 = j;
        }
      }
    }
  }

  static T cost(const Entry& e, const BBox<T, 2>& group_box) {
    BBox<T, 2> combined = group_box;
    combined.extend(e.box);
    return combined.area();
  }

  static void quadratic_split(const std::vector<Entry>& entries,
                               std::vector<Entry>& group_a,
                               std::vector<Entry>& group_b) {
    size_t s1, s2;
    pick_seeds(entries, s1, s2);
    group_a.push_back(entries[s1]);
    group_b.push_back(entries[s2]);

    std::vector<bool> taken(entries.size(), false);
    taken[s1] = taken[s2] = true;

    BBox<T, 2> box_a = entries[s1].box;
    BBox<T, 2> box_b = entries[s2].box;

    size_t remaining = entries.size() - 2;
    while (remaining > 0) {
      if (group_a.size() + remaining <= MIN_ENTRIES) {
        for (size_t i = 0; i < entries.size(); ++i) {
          if (!taken[i]) {
            group_a.push_back(entries[i]);
            taken[i] = true;
          }
        }
        break;
      }
      if (group_b.size() + remaining <= MIN_ENTRIES) {
        for (size_t i = 0; i < entries.size(); ++i) {
          if (!taken[i]) {
            group_b.push_back(entries[i]);
            taken[i] = true;
          }
        }
        break;
      }

      size_t best = entries.size();
      T max_diff = -std::numeric_limits<T>::max();
      for (size_t i = 0; i < entries.size(); ++i) {
        if (taken[i]) continue;
        T d_a = cost(entries[i], box_a);
        T d_b = cost(entries[i], box_b);
        T diff = std::abs(d_a - d_b);
        if (diff > max_diff) {
          max_diff = diff;
          best = i;
        }
      }

      T cost_a = cost(entries[best], box_a);
      T cost_b = cost(entries[best], box_b);
      if (cost_a < cost_b || (std::abs(cost_a - cost_b) < epsilon<T> && group_a.size() < group_b.size())) {
        group_a.push_back(entries[best]);
        box_a.extend(entries[best].box);
      } else {
        group_b.push_back(entries[best]);
        box_b.extend(entries[best].box);
      }
      taken[best] = true;
      --remaining;
    }
  }

  void insert_into(Node* node, const Entry& entry) {
    if (node->leaf) {
      node->entries.push_back(entry);
      node->box.extend(entry.box);
      if (node->entries.size() > MAX_ENTRIES)
        split_node(node);
      return;
    }

    size_t best = 0;
    T best_area = std::numeric_limits<T>::max();
    for (size_t i = 0; i < node->children.size(); ++i) {
      if (!node->children[i]) continue;
      BBox<T, 2> combined = node->children[i]->box;
      combined.extend(entry.box);
      T area = combined.area();
      if (area < best_area) {
        best_area = area;
        best = i;
      }
    }

    insert_into(node->children[best].get(), entry);
    node->box.extend(entry.box);
  }

  void split_node(Node* node) {
    std::vector<Entry> group_a, group_b;
    quadratic_split(node->entries, group_a, group_b);

    node->entries = std::move(group_a);
    node->leaf = false;
    node->box = BBox<T, 2>{};
    for (const auto& e : node->entries) node->box.extend(e.box);

    auto sibling = std::make_unique<Node>(std::move(group_b));
    node->children[0] = std::make_unique<Node>(node->entries);
    node->children[0]->leaf = true;
    node->children[1] = std::move(sibling);
  }

  void query_node(const Node* node, const BBox<T, 2>& region,
                  std::vector<size_t>& result) const {
    if (!node || !node->box.intersects(region)) return;
    if (node->leaf) {
      for (const auto& e : node->entries)
        if (e.box.intersects(region))
          result.push_back(e.id);
      return;
    }
    for (const auto& child : node->children)
      if (child) query_node(child.get(), region, result);
  }

  struct DistEntry {
    size_t id;
    T dist_sq;
    bool operator<(const DistEntry& o) const { return dist_sq < o.dist_sq; }
  };

  void nearest_node(const Node* node, const Point<T, 2>& query,
                    std::priority_queue<DistEntry>& heap, size_t k) const {
    if (!node) return;
    T d_sq = node->box.squared_distance(query);
    if (heap.size() == k && d_sq >= heap.top().dist_sq) return;

    if (node->leaf) {
      for (const auto& e : node->entries) {
        T dsq = query.squared_distance(e.box.center());
        if (heap.size() < k) {
          heap.push({e.id, dsq});
        } else if (dsq < heap.top().dist_sq) {
          heap.pop();
          heap.push({e.id, dsq});
        }
      }
      return;
    }

    for (const auto& child : node->children)
      if (child) nearest_node(child.get(), query, heap, k);
  }

public:
  using value_type = T;

  RTree() : root_(std::make_unique<Node>()) {}

  void insert(const BBox<T, 2>& box, size_t id) {
    insert_into(root_.get(), Entry{box, id});
  }

  std::vector<size_t> query(const BBox<T, 2>& region) const {
    std::vector<size_t> result;
    query_node(root_.get(), region, result);
    return result;
  }

  std::vector<size_t> nearest(const Point<T, 2>& p, size_t k) const {
    if (k == 0) return {};
    std::priority_queue<DistEntry> heap;
    nearest_node(root_.get(), p, heap, k);

    std::vector<size_t> result;
    result.reserve(heap.size());
    while (!heap.empty()) {
      result.push_back(heap.top().id);
      heap.pop();
    }
    std::ranges::reverse(result);
    return result;
  }
};

namespace detail {

template <scalar T>
std::vector<Polygon<T>> clip_polygon_by_edge(const Polygon<T>& subject,
                                                     const Point<T, 2>& e0,
                                                     const Point<T, 2>& e1) {
  std::vector<Point<T, 2>> output;
  const auto& verts = subject.vertices();
  if (verts.empty()) return {};

  Point<T, 2> S = verts.back();
  for (const auto& E : verts) {
    Vector<T, 2> edge_dir(e0, e1);
    T side_S = cross(edge_dir.to_point(), S - e0);
    T side_E = cross(edge_dir.to_point(), E - e0);

    if (side_E >= T{0}) {
      if (side_S < T{0}) {
        T t = cross(S - e0, edge_dir.to_point()) / cross(S - E, edge_dir.to_point());
        output.push_back(S + (E - S) * t);
      }
      output.push_back(E);
    } else if (side_S >= T{0}) {
      T t = cross(S - e0, edge_dir.to_point()) / cross(S - E, edge_dir.to_point());
      output.push_back(S + (E - S) * t);
    }
    S = E;
  }

  if (output.empty()) return {};
  return {Polygon<T>(std::move(output))};
}

} // namespace detail

template <scalar T>
std::vector<Polygon<T>> map_overlay(const std::vector<Polygon<T>>& layer_a,
                                     const std::vector<Polygon<T>>& layer_b) {
  std::vector<Polygon<T>> result;
  for (const auto& poly_a : layer_a) {
    for (const auto& poly_b : layer_b) {
      auto bbox_a = poly_a.bbox();
      auto bbox_b = poly_b.bbox();
      if (!bbox_a.intersects(bbox_b)) continue;

      std::vector<Polygon<T>> current = {poly_a};
      const auto& clip_verts = poly_b.vertices();
      size_t n = clip_verts.size();
      for (size_t i = 0; i < n; ++i) {
        const auto& e0 = clip_verts[i];
        const auto& e1 = clip_verts[(i + 1) % n];
        std::vector<Polygon<T>> next;
        for (const auto& poly : current) {
          auto clipped = detail::clip_polygon_by_edge(poly, e0, e1);
          for (auto& p : clipped)
            if (!p.vertices().empty())
              next.push_back(std::move(p));
        }
        current = std::move(next);
        if (current.empty()) break;
      }
      for (auto& poly : current)
        result.push_back(std::move(poly));
    }
  }
  return result;
}

namespace detail {

template <scalar T>
struct SquareCase {
  std::array<Point<T, 2>, 4> corners;
  T val[4];
  T iso;

  static Point<T, 2> lerp(const Point<T, 2>& a, const Point<T, 2>& b, T va, T vb, T iso) {
    if (std::abs(vb - va) < epsilon<T>) return (a + b) / T{2};
    T t = (iso - va) / (vb - va);
    return a + (b - a) * t;
  }

  void segments(std::vector<Segment<T, 2>>& out) const {
    int code = 0;
    for (int i = 0; i < 4; ++i)
      if (val[i] >= iso) code |= (1 << i);
    if (code == 0 || code == 15) return;

    Point<T, 2> mid[4];
    mid[0] = lerp(corners[0], corners[1], val[0], val[1], iso);
    mid[1] = lerp(corners[1], corners[2], val[1], val[2], iso);
    mid[2] = lerp(corners[2], corners[3], val[2], val[3], iso);
    mid[3] = lerp(corners[3], corners[0], val[3], val[0], iso);

    auto emit = [&](int a, int b) {
      out.emplace_back(mid[a], mid[b]);
    };

    switch (code) {
      case 1: case 14: emit(0, 3); break;
      case 2: case 13: emit(0, 1); break;
      case 3: case 12: emit(3, 1); break;
      case 4: case 11: emit(1, 2); break;
      case 5: emit(0, 3); emit(1, 2); break;
      case 6: case 9: emit(0, 2); break;
      case 7: case 8: emit(2, 3); break;
      case 10: emit(0, 3); emit(0, 1); break;
    }
  }
};

} // namespace detail

template <scalar T>
std::vector<Segment<T, 2>> marching_squares(
    const std::vector<std::vector<T>>& grid,
    const BBox<T, 2>& bounds,
    T isovalue) {
  std::vector<Segment<T, 2>> result;
  if (grid.empty() || grid[0].empty()) return result;

  size_t rows = grid.size();
  size_t cols = grid[0].size();
  if (rows < 2 || cols < 2) return result;

  T dx = (bounds.max().x() - bounds.min().x()) / static_cast<T>(cols - 1);
  T dy = (bounds.max().y() - bounds.min().y()) / static_cast<T>(rows - 1);

  for (size_t r = 0; r < rows - 1; ++r) {
    for (size_t c = 0; c < cols - 1; ++c) {
      T x = bounds.min().x() + static_cast<T>(c) * dx;
      T y = bounds.min().y() + static_cast<T>(r) * dy;

      detail::SquareCase<T> sc{
        .corners = {
          Point<T, 2>{x, y + dy},
          Point<T, 2>{x + dx, y + dy},
          Point<T, 2>{x + dx, y},
          Point<T, 2>{x, y}
        },
        .val = {grid[r][c], grid[r][c + 1], grid[r + 1][c + 1], grid[r + 1][c]},
        .iso = isovalue
      };
      sc.segments(result);
    }
  }

  return result;
}

namespace detail {

template <scalar T>
struct Triangle {
  Point<T, 2> a, b, c;
  T za, zb, zc;

  bool contains(const Point<T, 2>& p) const {
    T d1 = cross(b - a, p - a);
    T d2 = cross(c - b, p - b);
    T d3 = cross(a - c, p - c);
    bool neg = (d1 < T{0}) || (d2 < T{0}) || (d3 < T{0});
    bool pos = (d1 > T{0}) || (d2 > T{0}) || (d3 > T{0});
    return !(neg && pos);
  }

  T interpolate(const Point<T, 2>& p) const {
    Vector<T, 2> v0(c - a), v1(b - a), v2(p - a);
    T d00 = v0.dot(v0);
    T d01 = v0.dot(v1);
    T d11 = v1.dot(v1);
    T d20 = v2.dot(v0);
    T d21 = v2.dot(v1);
    T denom = d00 * d11 - d01 * d01;
    if (approx_zero(denom)) return (za + zb + zc) / T{3};
    T beta  = (d11 * d20 - d01 * d21) / denom;
    T gamma = (d00 * d21 - d01 * d20) / denom;
    T alpha = T{1} - beta - gamma;
    return alpha * zc + beta * za + gamma * zb;
  }
};

template <scalar T>
std::vector<detail::Triangle<T>> build_tin(std::span<const Point<T, 3>> samples) {
  std::vector<detail::Triangle<T>> tris;
  if (samples.size() < 3) return tris;

  size_t n = samples.size();
  for (size_t i = 2; i < n; ++i) {
    tris.push_back({
      Point<T, 2>{samples[0].x(), samples[0].y()},
      Point<T, 2>{samples[i-1].x(), samples[i-1].y()},
      Point<T, 2>{samples[i].x(), samples[i].y()},
      samples[0].z(),
      samples[i-1].z(),
      samples[i].z()
    });
  }
  return tris;
}

} // namespace detail

template <scalar T>
T terrain_interpolation(std::span<const Point<T, 3>> samples,
                         const Point<T, 2>& query) {
  auto tris = detail::build_tin(samples);
  for (const auto& tri : tris) {
    if (tri.contains(query))
      return tri.interpolate(query);
  }

  T closest_dist = std::numeric_limits<T>::max();
  T value = T{};
  for (const auto& s : samples) {
    T d = Point<T, 2>{s.x(), s.y()}.squared_distance(query);
    if (d < closest_dist) {
      closest_dist = d;
      value = s.z();
    }
  }
  return value;
}

} // namespace geom
