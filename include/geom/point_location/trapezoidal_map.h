#pragma once

#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <algorithm>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <ranges>
#include <span>
#include <variant>
#include <vector>

namespace geom {

template <scalar T>
class TrapezoidalMap {
  static constexpr size_t npos = std::numeric_limits<size_t>::max();

  struct Trapezoid {
    std::optional<size_t> top;
    std::optional<size_t> bottom;
    T left_x;
    T right_x;
    Point<T, 2> left_pt;
    Point<T, 2> right_pt;
    size_t ul = npos;
    size_t ur = npos;
    size_t ll = npos;
    size_t lr = npos;
  };

  struct XNode { T x; size_t left; size_t right; };
  struct YNode { size_t seg; size_t above; size_t below; };
  struct Leaf  { size_t trap; };

  using DagNode = std::variant<XNode, YNode, Leaf>;

  std::vector<Segment<T, 2>> segments_;
  std::vector<Trapezoid> traps_;
  std::vector<DagNode> dag_;
  size_t root_ = npos;

  T seg_y_at(size_t si, T x) const {
    const auto& s = segments_[si];
    T dx = s.b().x() - s.a().x();
    if (std::abs(dx) < epsilon<T>) return (s.a().y() + s.b().y()) / T{2};
    T t = (x - s.a().x()) / dx;
    return s.a().y() + t * (s.b().y() - s.a().y());
  }

  size_t add_trap(std::optional<size_t> top, std::optional<size_t> bottom,
                  T lx, T rx, Point<T, 2> lp, Point<T, 2> rp) {
    size_t id = traps_.size();
    traps_.push_back({top, bottom, lx, rx, lp, rp, npos, npos, npos, npos});
    return id;
  }

  size_t add_leaf(size_t trap_id) {
    size_t id = dag_.size();
    dag_.push_back(Leaf{trap_id});
    return id;
  }

  size_t add_xnode(T x, size_t left, size_t right) {
    size_t id = dag_.size();
    dag_.push_back(XNode{x, left, right});
    return id;
  }

  size_t add_ynode(size_t seg, size_t above, size_t below) {
    size_t id = dag_.size();
    dag_.push_back(YNode{seg, above, below});
    return id;
  }

  size_t locate_trap(const Point<T, 2>& pt) const {
    size_t node = root_;
    while (true) {
      const auto& n = dag_[node];
      if (const auto* x = std::get_if<XNode>(&n)) {
        node = pt.x() < x->x ? x->left : x->right;
      } else if (const auto* y = std::get_if<YNode>(&n)) {
        const auto& seg = segments_[y->seg];
        auto orient = orientation(seg.a(), seg.b(), pt);
        node = orient > T{0} ? y->above : y->below;
      } else {
        return std::get<Leaf>(n).trap;
      }
    }
  }

  size_t find_leaf(size_t trap_id) const {
    for (size_t i = 0; i < dag_.size(); ++i) {
      if (const auto* leaf = std::get_if<Leaf>(&dag_[i]))
        if (leaf->trap == trap_id) return i;
    }
    return npos;
  }

  std::pair<size_t, size_t> split_vertical(size_t trap_id, T split_x,
                                            const Point<T, 2>& split_pt) {
    auto& trap = traps_[trap_id];
    size_t left_id = add_trap(trap.top, trap.bottom,
                              trap.left_x, split_x,
                              trap.left_pt, split_pt);
    size_t right_id = add_trap(trap.top, trap.bottom,
                               split_x, trap.right_x,
                               split_pt, trap.right_pt);

    auto& left = traps_[left_id];
    auto& right = traps_[right_id];

    left.ul = trap.ul;
    left.ll = trap.ll;
    left.ur = right_id;
    left.lr = right_id;

    right.ul = left_id;
    right.ll = left_id;
    right.ur = trap.ur;
    right.lr = trap.lr;

    if (trap.ul != npos) traps_[trap.ul].ur = left_id;
    if (trap.ll != npos) traps_[trap.ll].lr = left_id;
    if (trap.ur != npos) traps_[trap.ur].ul = right_id;
    if (trap.lr != npos) traps_[trap.lr].ll = right_id;

    return {left_id, right_id};
  }

  std::pair<size_t, size_t> split_horizontal(size_t trap_id, size_t si) {
    auto& trap = traps_[trap_id];

    T y_left = seg_y_at(si, trap.left_x);
    T y_right = seg_y_at(si, trap.right_x);

    size_t above_id = add_trap(trap.top, si,
                               trap.left_x, trap.right_x,
                               trap.left_pt, trap.right_pt);
    size_t below_id = add_trap(si, trap.bottom,
                               trap.left_x, trap.right_x,
                               {trap.left_x, y_left},
                               {trap.right_x, y_right});

    auto& above = traps_[above_id];
    auto& below = traps_[below_id];

    above.ul = trap.ul;
    above.ur = trap.ur;
    above.ll = npos;
    above.lr = npos;

    below.ul = npos;
    below.ur = npos;
    below.ll = trap.ll;
    below.lr = trap.lr;

    if (trap.ul != npos) traps_[trap.ul].ur = above_id;
    if (trap.ur != npos) traps_[trap.ur].ul = above_id;
    if (trap.ll != npos) traps_[trap.ll].lr = below_id;
    if (trap.lr != npos) traps_[trap.lr].ll = below_id;

    return {above_id, below_id};
  }

  bool insert_segment(size_t si) {
    const auto& seg = segments_[si];
    Point<T, 2> p1 = seg.a().x() < seg.b().x() ? seg.a() : seg.b();
    Point<T, 2> p2 = seg.a().x() < seg.b().x() ? seg.b() : seg.a();

    if (std::abs(p1.x() - p2.x()) < epsilon<T>)
      return true;

    std::vector<size_t> intersected;
    size_t cur = locate_trap(p1);

    while (true) {
      intersected.push_back(cur);
      const auto& trap = traps_[cur];

      if (p2.x() <= trap.right_x + epsilon<T>)
        break;

      if (orientation(p1, p2, trap.right_pt) > T{0})
        cur = trap.lr;
      else
        cur = trap.ur;

      if (cur == npos) return false;
    }

    for (size_t i = 0; i < intersected.size(); ++i) {
      size_t tid = intersected[i];
      const auto& trap = traps_[tid];

      size_t leaf_idx = find_leaf(tid);
      if (leaf_idx == npos) return false;

      bool first = (i == 0);
      bool last = (i == intersected.size() - 1);
      bool p1_interior = first && p1.x() > trap.left_x + epsilon<T>;
      bool p2_interior = last && p2.x() < trap.right_x - epsilon<T>;

      if (p1_interior) {
        auto [left_t, right_t] = split_vertical(tid, p1.x(), p1);
        auto [above_t, below_t] = split_horizontal(right_t, si);

        size_t al = add_leaf(above_t);
        size_t bl = add_leaf(below_t);
        size_t yn = add_ynode(si, al, bl);
        size_t ll = add_leaf(left_t);

        if (p2_interior) {
          auto [ul, ur] = split_vertical(above_t, p2.x(), p2);
          auto [dl, dr] = split_vertical(below_t, p2.x(), p2);
          dag_[al] = XNode{p2.x(), add_leaf(ul), add_leaf(ur)};
          dag_[bl] = XNode{p2.x(), add_leaf(dl), add_leaf(dr)};
        }

        dag_[leaf_idx] = XNode{p1.x(), ll, yn};
      } else if (p2_interior) {
        auto [above_t, below_t] = split_horizontal(tid, si);
        auto [ul, ur] = split_vertical(above_t, p2.x(), p2);
        auto [dl, dr] = split_vertical(below_t, p2.x(), p2);

        size_t xa = add_xnode(p2.x(), add_leaf(ul), add_leaf(ur));
        size_t xb = add_xnode(p2.x(), add_leaf(dl), add_leaf(dr));
        dag_[leaf_idx] = YNode{si, xa, xb};
      } else {
        auto [above_t, below_t] = split_horizontal(tid, si);
        size_t al = add_leaf(above_t);
        size_t bl = add_leaf(below_t);
        dag_[leaf_idx] = YNode{si, al, bl};
      }
    }

    return true;
  }

public:
  bool build(std::span<Segment<T, 2>> segments) {
    segments_.assign(segments.begin(), segments.end());
    if (segments_.empty()) return false;

    T min_x = std::numeric_limits<T>::max();
    T max_x = std::numeric_limits<T>::lowest();
    T min_y = std::numeric_limits<T>::max();
    T max_y = std::numeric_limits<T>::lowest();

    for (const auto& s : segments_) {
      min_x = std::min({min_x, s.a().x(), s.b().x()});
      max_x = std::max({max_x, s.a().x(), s.b().x()});
      min_y = std::min({min_y, s.a().y(), s.b().y()});
      max_y = std::max({max_y, s.a().y(), s.b().y()});
    }

    T dx = (max_x - min_x) * T{0.1} + T{1};
    T dy = (max_y - min_y) * T{0.1} + T{1};
    min_x -= dx;
    max_x += dx;
    min_y -= dy;
    max_y += dy;

    size_t init = add_trap(std::nullopt, std::nullopt,
                           min_x, max_x,
                           {min_x, min_y}, {max_x, max_y});
    root_ = add_leaf(init);

    std::vector<size_t> order(segments_.size());
    std::iota(order.begin(), order.end(), size_t{0});
    std::shuffle(order.begin(), order.end(),
                 std::mt19937{std::random_device{}()});

    for (size_t si : order)
      if (!insert_segment(si)) return false;

    return true;
  }

  [[nodiscard]] size_t locate(const Point<T, 2>& pt) const {
    if (dag_.empty() || root_ == npos) return npos;
    return locate_trap(pt);
  }
};

} // namespace geom
