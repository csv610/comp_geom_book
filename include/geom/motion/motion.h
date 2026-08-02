#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/transform.h>
#include <geom/core/vector.h>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <functional>
#include <limits>
#include <ranges>
#include <span>
#include <vector>

namespace geom {
namespace motion {

template <scalar T>
class KDS {
  std::vector<Point<T, 2>> points_;
  std::vector<Vector<T, 2>> velocities_;
  T current_time_{};

  struct Certificate {
    size_t object;
    T trigger_time;
    std::function<bool(std::span<const Point<T, 2>>)> predicate;
  };
  std::vector<Certificate> certs_;

public:
  struct KineticEvent {
    size_t object;
    T time;
  };

  explicit KDS(std::span<const Point<T, 2>> initial)
      : points_(initial.begin(), initial.end()) {
    velocities_.resize(points_.size());
  }

  void set_velocity(size_t idx, const Vector<T, 2>& v) {
    if (idx >= velocities_.size())
      velocities_.resize(idx + 1);
    velocities_[idx] = v;
  }

  template <typename Pred>
    requires std::predicate<Pred, std::span<const Point<T, 2>>>
  KineticEvent schedule_event(size_t obj, Pred&& predicate, T time) {
    certs_.push_back(Certificate{obj, time, std::forward<Pred>(predicate)});
    return {obj, time};
  }

  std::vector<KineticEvent> advance(T time) {
    T dt = time - current_time_;
    if (dt < T{0}) return {};
    current_time_ = time;
    for (size_t i = 0; i < points_.size(); ++i)
      if (i < velocities_.size())
        points_[i] = points_[i] + velocities_[i] * dt;
    std::vector<KineticEvent> triggered;
    for (auto& c : certs_) {
      if (time >= c.trigger_time && !c.predicate(std::span<const Point<T, 2>>(points_)))
        triggered.push_back({c.object, c.trigger_time});
    }
    auto removed = std::ranges::remove_if(certs_, [&](const Certificate& c) {
      return time >= c.trigger_time;
    });
    certs_.erase(removed.begin(), removed.end());
    return triggered;
  }

  std::span<const Point<T, 2>> current_configuration() const {
    return std::span<const Point<T, 2>>(points_);
  }
};

template <scalar T>
  requires floating_point<T>
Point<T, 3> slerp(const Point<T, 3>& from, const Point<T, 3>& to, T t) {
  T dot = from.x() * to.x() + from.y() * to.y() + from.z() * to.z();
  dot = std::clamp(dot, T{-1}, T{1});
  T theta = std::acos(dot);
  if (approx_zero(theta))
    return from;
  T sin_theta = std::sin(theta);
  T a = std::sin((T{1} - t) * theta) / sin_theta;
  T b = std::sin(t * theta) / sin_theta;
  return Point<T, 3>{
      a * from.x() + b * to.x(),
      a * from.y() + b * to.y(),
      a * from.z() + b * to.z()};
}

template <scalar T>
  requires floating_point<T>
Transform3D<T> interpolate_rigid_motion(
    const Transform3D<T>& from,
    const Transform3D<T>& to,
    T t) {
  auto m1 = from.matrix();
  auto m2 = to.matrix();
  Vector<T, 3> t1{m1(0, 3), m1(1, 3), m1(2, 3)};
  Vector<T, 3> t2{m2(0, 3), m2(1, 3), m2(2, 3)};
  Vector<T, 3> t_interp = t1 + (t2 - t1) * t;
  Matrix<T, 3, 3> r1, r2;
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j) {
      r1(i, j) = m1(i, j);
      r2(i, j) = m2(i, j);
    }
  Matrix<T, 3, 3> r_interp;
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      r_interp(i, j) = r1(i, j) + t * (r2(i, j) - r1(i, j));
  if constexpr (floating_point<T>) {
    Vector<T, 3> c0{r_interp(0, 0), r_interp(1, 0), r_interp(2, 0)};
    Vector<T, 3> c1{r_interp(0, 1), r_interp(1, 1), r_interp(2, 1)};
    Vector<T, 3> c2{r_interp(0, 2), r_interp(1, 2), r_interp(2, 2)};
    c0 = c0.normalized();
    c1 = c1 - c0 * c0.dot(c1);
    c1 = c1.normalized();
    c2 = cross(c0, c1);
    r_interp(0, 0) = c0.x(); r_interp(1, 0) = c0.y(); r_interp(2, 0) = c0.z();
    r_interp(0, 1) = c1.x(); r_interp(1, 1) = c1.y(); r_interp(2, 1) = c1.z();
    r_interp(0, 2) = c2.x(); r_interp(1, 2) = c2.y(); r_interp(2, 2) = c2.z();
  }
  Matrix<T, 4, 4> result = Matrix<T, 4, 4>::identity();
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      result(i, j) = r_interp(i, j);
  result(0, 3) = t_interp.x();
  result(1, 3) = t_interp.y();
  result(2, 3) = t_interp.z();
  return Transform3D<T>(result);
}

template <scalar T>
Point<T, 2> de_casteljau(std::span<const Point<T, 2>> control_points, T t) {
  size_t n = control_points.size();
  if (n == 0) return Point<T, 2>{};
  if (n == 1) return control_points[0];
  std::vector<Point<T, 2>> work(control_points.begin(), control_points.end());
  for (size_t k = 1; k < n; ++k)
    for (size_t i = 0; i < n - k; ++i)
      work[i] = work[i] * (T{1} - t) + work[i + 1] * t;
  return work[0];
}

} // namespace motion
} // namespace geom
