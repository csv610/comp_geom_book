# Chapter 42: Geometric Intersection

## 42.1 Overview

Geometric intersection problems ask whether two or more geometric objects intersect, find all intersecting pairs, or compute their intersection region. These problems arise in CAD, VLSI design, geographic information systems, and computer graphics.

## 42.2 Mathematical Background

Key algorithmic patterns:

- **Line sweep (plane sweep)**: Move a line across the plane maintaining a status structure; detect intersections when relative order changes. Bentley–Ottmann finds all $k$ segment intersections in $O((n + k) \log n)$.
- **Interval trees**: For axis-aligned segment intersection; $O(\log n + k)$ query.
- **Segment trees**: For stabbing queries (which intervals cover a point).
- **D&C on intersections**: Edelsbrunner and Chazelle's optimal $O(n \log n + k)$ algorithm for orthogonal segment intersection.

The lower bound for reporting all intersections among $n$ line segments is $\Omega(n \log n + k)$.

## 42.3 Bentley–Ottmann Sweep-Line Algorithm

```cpp
#include <geom/point2.h>
#include <geom/segment2.h>
#include <vector>
#include <set>
#include <map>
#include <queue>
#include <optional>
#include <concepts>

namespace geom {

enum class EventType { LeftEndpoint, RightEndpoint, Intersection };

template <std::floating_point T>
struct Event {
    Point2<T> pt;
    EventType type;
    size_t seg_a, seg_b; // segment indices (seg_b used for intersection)
    auto operator<=>(Event const&) const = default;
};

template <std::floating_point T>
class BentleyOttmann {
public:
    using Segment = Segment2<T>;
    using Point = Point2<T>;

    struct Intersection {
        Point pt;
        size_t seg_a, seg_b;
    };

    explicit BentleyOttmann(std::vector<Segment> segments)
        : segs_{std::move(segments)} {}

    auto compute_intersections() -> std::vector<Intersection> {
        std::vector<Intersection> result;
        init_event_queue();
        init_status();

        while (!event_queue_.empty()) {
            auto ev = event_queue_.top();
            event_queue_.pop();

            switch (ev.type) {
                case EventType::LeftEndpoint: {
                    auto it = status_.insert(ev.seg_a).first;
                    check_neighbors(it, result);
                    break;
                }
                case EventType::RightEndpoint: {
                    auto it = status_.find(ev.seg_a);
                    if (it != status_.end()) {
                        auto next = std::next(it);
                        auto prev = (it != status_.begin()) ? std::prev(it) : status_.end();
                        status_.erase(it);
                        if (prev != status_.end() && next != status_.end()) {
                            check_intersection(segs_[*prev], segs_[*next],
                                              ev.pt.y, result);
                        }
                    }
                    break;
                }
                case EventType::Intersection: {
                    result.push_back({ev.pt, ev.seg_a, ev.seg_b});
                    // Swap segments in status
                    auto it_a = status_.find(ev.seg_a);
                    auto it_b = status_.find(ev.seg_b);
                    if (it_a != status_.end() && it_b != status_.end() &&
                        std::distance(it_a, it_b) != 0) {
                        status_.erase(it_a);
                        status_.erase(it_b);
                    }
                    // Re-insert to update order
                    status_.insert(ev.seg_a);
                    status_.insert(ev.seg_b);
                    break;
                }
            }
        }
        return result;
    }

private:
    struct StatusCompare {
        T sweep_y;
        bool operator()(size_t a, size_t b) const {
            // Compare segment positions at sweep line y
            auto xa = segs_[a].x_at_y(sweep_y);
            auto xb = segs_[b].x_at_y(sweep_y);
            if (xa == xb) return a < b;
            return xa < xb;
        }
        std::vector<Segment> const& segs_;
    };

    void init_event_queue() {
        for (auto const& [i, seg] : segs_ | std::views::enumerate) {
            auto [l, r] = seg.left_right();
            event_queue_.push({l, EventType::LeftEndpoint, i, i});
            event_queue_.push({r, EventType::RightEndpoint, i, i});
        }
    }

    void init_status() {
        // ...
    }

    void check_neighbors(auto it, std::vector<Intersection>& result) {
        if (it != status_.begin()) {
            auto prev = std::prev(it);
            check_intersection(segs_[*prev], segs_[*it], T{}, result);
        }
        auto next = std::next(it);
        if (next != status_.end()) {
            check_intersection(segs_[*it], segs_[*next], T{}, result);
        }
    }

    void check_intersection(Segment const& a, Segment const& b, T y,
                            std::vector<Intersection>& result) {
        auto pt = intersect_segments(a, b);
        if (pt && pt->y >= y) {
            event_queue_.push({*pt, EventType::Intersection,
                              find_seg_index(a), find_seg_index(b)});
        }
    }

    auto find_seg_index(Segment const& s) const -> size_t;

    std::vector<Segment> segs_;
    std::priority_queue<Event<T>, std::vector<Event<T>>, std::greater<>> event_queue_;
    std::set<size_t, StatusCompare> status_;
};

} // namespace geom
```

## 42.4 Interval Tree for Orthogonal Segment Intersection

```cpp
namespace geom {

template <std::floating_point T>
class IntervalTree {
public:
    struct Interval {
        T low, high;
        size_t id;
    };

    explicit IntervalTree(std::vector<Interval> intervals) {
        std::ranges::sort(intervals, {}, &Interval::low);
        root_ = build(intervals, 0, intervals.size());
    }

    auto query_stabbing(T pt) const -> std::vector<size_t> {
        std::vector<size_t> result;
        stab(root_.get(), pt, result);
        return result;
    }

private:
    struct Node {
        T x_median;
        std::vector<size_t> left_of_median;  // sorted by high (descending)
        std::vector<size_t> right_of_median; // sorted by low  (ascending)
        std::unique_ptr<Node> left, right;
    };

    auto build(std::span<Interval> intervals, size_t l, size_t r) -> std::unique_ptr<Node> {
        if (l >= r) return nullptr;
        auto mid = (intervals[l].low + intervals[r - 1].high) / T{2};
        auto node = std::make_unique<Node>();
        node->x_median = mid;

        std::vector<Interval> left_is, right_is, mid_is;
        for (auto const& iv : intervals.subspan(l, r - l)) {
            if (iv.high < mid) left_is.push_back(iv);
            else if (iv.low > mid) right_is.push_back(iv);
            else {
                node->left_of_median.push_back(iv.id);
                node->right_of_median.push_back(iv.id);
            }
        }

        std::ranges::sort(node->left_of_median, std::greater<>{},
            [this](size_t id) { return intervals_.at(id).high; });
        std::ranges::sort(node->right_of_median, {},
            [this](size_t id) { return intervals_.at(id).low; });

        // Recursively build children
        // (linear-time partition of remaining intervals)
        node->left  = build(left_is, 0, left_is.size());
        node->right = build(right_is, 0, right_is.size());
        return node;
    }

    void stab(Node const* node, T pt, std::vector<size_t>& out) const {
        if (!node) return;
        if (pt < node->x_median) {
            for (auto id : node->left_of_median) {
                if (intervals_.at(id).high >= pt) out.push_back(id);
                else break;
            }
            stab(node->left.get(), pt, out);
        } else {
            for (auto id : node->right_of_median) {
                if (intervals_.at(id).low <= pt) out.push_back(id);
                else break;
            }
            stab(node->right.get(), pt, out);
        }
    }

    std::unordered_map<size_t, Interval> intervals_;
    std::unique_ptr<Node> root_;
};

} // namespace geom
```

## 42.5 Convex Polygon Intersection

The intersection of two convex polygons can be computed in $O(n + m)$ time using the rotating calipers method (O'Rourke) or the plane-sweep approach.

## 42.6 References

1. Bentley, J.L., Ottmann, T.A.: Algorithms for reporting and counting geometric intersections. IEEE Trans. Comput. 28(9), 643–647 (1979).
2. Chazelle, B., Edelsbrunner, H.: An optimal algorithm for intersecting line segments in the plane. J. ACM 39(1), 1–54 (1992).
3. de Berg, M., Cheong, O., van Kreveld, M., Overmars, M.: Computational Geometry: Algorithms and Applications, 3rd edn. Springer (2008).
4. O'Rourke, J.: Computational Geometry in C, 2nd edn. Cambridge University Press (1998).
5. Edelsbrunner, H., Maurer, H.A.: On the intersection of orthogonal objects. Inf. Process. Lett. 13(4-5), 177–181 (1981).
6. Preparata, F.P., Shamos, M.I.: Computational Geometry: An Introduction. Springer (1985).
