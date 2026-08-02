#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/line.h>
#include <geom/core/segment.h>
#include <geom/core/matrix.h>

#include <chrono>
#include <concepts>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

namespace geom {

struct GeometryPolicy {
  struct RobustPolicy {
    using exact_type = long double;
  };
  struct FastPolicy {
    using exact_type = double;
  };
};

template <scalar T, typename Policy = GeometryPolicy::FastPolicy>
class RobustPoint {
  T x_, y_;
  using exact_type = typename Policy::exact_type;

public:
  using value_type = T;
  using policy_type = Policy;

  constexpr RobustPoint() noexcept : x_(T{0}), y_(T{0}) {}
  constexpr RobustPoint(T x, T y) noexcept : x_(x), y_(y) {}

  [[nodiscard]] constexpr T x() const noexcept { return x_; }
  [[nodiscard]] constexpr T y() const noexcept { return y_; }

  [[nodiscard]] constexpr RobustPoint operator+(const RobustPoint& o) const noexcept {
    return RobustPoint(x_ + o.x_, y_ + o.y_);
  }
  [[nodiscard]] constexpr RobustPoint operator-(const RobustPoint& o) const noexcept {
    return RobustPoint(x_ - o.x_, y_ - o.y_);
  }

  [[nodiscard]] constexpr T cross(const RobustPoint& o) const noexcept {
    return x_ * o.y_ - y_ * o.x_;
  }

  [[nodiscard]] constexpr int orient(const RobustPoint& b, const RobustPoint& c) const noexcept {
    exact_type val = exact_type(b.x_ - x_) * exact_type(c.y_ - y_)
                   - exact_type(b.y_ - y_) * exact_type(c.x_ - x_);
    if (val > exact_type{0}) return 1;
    if (val < exact_type{0}) return -1;
    return 0;
  }

  [[nodiscard]] constexpr bool operator==(const RobustPoint&) const = default;
};

template <scalar T>
struct CGALPoint {
  using type = Point<T, 2>;
};
template <scalar T>
struct CGALVector {
  using type = Vector<T, 2>;
};
template <scalar T>
struct CGALSegment {
  using type = Segment<T, 2>;
};
template <scalar T>
struct CGALLine {
  using type = Line<T, 2>;
};

template <scalar T>
using CGALPoint_t = typename CGALPoint<T>::type;
template <scalar T>
using CGALVector_t = typename CGALVector<T>::type;
template <scalar T>
using CGALSegment_t = typename CGALSegment<T>::type;
template <scalar T>
using CGALLine_t = typename CGALLine<T>::type;

template <scalar T>
struct cgal_kernel_adapter {
  using Point_2  = CGALPoint_t<T>;
  using Vector_2 = CGALVector_t<T>;
  using Segment_2 = CGALSegment_t<T>;
  using Line_2   = CGALLine_t<T>;

  [[nodiscard]] static Point_2 make_point(T x, T y) noexcept {
    return Point_2{x, y};
  }

  [[nodiscard]] static Vector_2 make_vector(T x, T y) noexcept {
    return Vector_2{x, y};
  }

  [[nodiscard]] static T squared_distance(const Point_2& a, const Point_2& b) noexcept {
    return a.squared_distance(b);
  }

  [[nodiscard]] static T orientation(const Point_2& a, const Point_2& b, const Point_2& c) noexcept {
    return cross(b - a, c - a);
  }
};

template <scalar T>
struct leda_graph_adapter {
  struct leda_node {
    size_t id;
    explicit leda_node(size_t id_) noexcept : id(id_) {}
    bool operator==(const leda_node& o) const noexcept { return id == o.id; }
    bool operator!=(const leda_node& o) const noexcept { return id != o.id; }
  };

  struct leda_edge {
    size_t id;
    explicit leda_edge(size_t id_) noexcept : id(id_) {}
    bool operator==(const leda_edge& o) const noexcept { return id == o.id; }
    bool operator!=(const leda_edge& o) const noexcept { return id != o.id; }
  };

  struct leda_graph {
    size_t next_node_id{0}, next_edge_id{0};
    std::vector<std::vector<leda_edge>> adj;
    std::vector<leda_node> nodes_;

    leda_node new_node() {
      leda_node n(next_node_id++);
      adj.emplace_back();
      nodes_.push_back(n);
      return n;
    }

    leda_edge new_edge(const leda_node& src, const leda_node& dst) {
      leda_edge e(next_edge_id++);
      adj[src.id].push_back(e);
      return e;
    }

    [[nodiscard]] size_t number_of_nodes() const noexcept { return nodes_.size(); }
    [[nodiscard]] size_t number_of_edges() const noexcept {
      size_t cnt = 0;
      for (const auto& al : adj) cnt += al.size();
      return cnt;
    }

    [[nodiscard]] const std::vector<leda_edge>& edges_of(const leda_node& n) const noexcept {
      return adj[n.id];
    }

    [[nodiscard]] const std::vector<leda_node>& nodes() const noexcept {
      return nodes_;
    }
  };
};

class benchmark_timer {
  using clock = std::chrono::high_resolution_clock;
  clock::time_point start_;

public:
  benchmark_timer() noexcept : start_(clock::now()) {}
  void reset() noexcept { start_ = clock::now(); }

  [[nodiscard]] double elapsed_ms() const noexcept {
    auto end = clock::now();
    return std::chrono::duration<double, std::milli>(end - start_).count();
  }
};

class progress_indicator {
  size_t total_;
  size_t current_{0};
  size_t bar_width_;
  std::string prefix_;
  bool finished_{false};

public:
  explicit progress_indicator(size_t total, size_t bar_width = 50,
                              std::string prefix = "")
      : total_(total), bar_width_(bar_width), prefix_(std::move(prefix)) {
    update(0);
  }

  void update(size_t progress) {
    current_ = std::min(progress, total_);
    if (total_ == 0) return;
    float ratio = float(current_) / float(total_);
    size_t filled = size_t(ratio * bar_width_);
    std::cout << "\r" << prefix_ << " [";
    for (size_t i = 0; i < bar_width_; ++i)
      std::cout << (i < filled ? '#' : (i == filled ? '>' : ' '));
    std::cout << "] " << std::setw(3)
              << size_t(ratio * 100.0f) << "%"
              << std::flush;
    if (current_ >= total_) {
      if (!finished_) {
        finished_ = true;
        std::cout << std::endl;
      }
    }
  }

  void tick() { update(current_ + 1); }

  ~progress_indicator() {
    if (!finished_) {
      finished_ = true;
      std::cout << std::endl;
    }
  }
};

} // namespace geom
