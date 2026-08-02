# Chapter 53: Modeling Motion

## 53.1 Introduction

Modeling motion encompasses the description, interpolation, and simulation of moving objects. Key geometric structures include the space of rigid motions $SE(3)$, trajectories, and deformation fields. **Kinetic data structures** (KDS) maintain geometric properties of moving points.

## 53.2 Rigid Motion and Interpolation

A rigid motion $g(t) \in SE(3)$ is a continuous curve in the Lie group of rotations and translations. Given keyframe poses $g_0, g_1$, we interpolate via:

\[
g(t) = g_0 \exp(t \cdot \log(g_0^{-1} g_1))
\]

using the exponential/log map on $SE(3)$.

## 53.3 Kinetic Data Structures

A KDS maintains a geometric attribute (e.g., convex hull, closest pair) of moving points under continuous motion. It consists of:

- **Certificate**: a predicate test that certifies correctness
- **Failure event**: when a certificate fails, the structure is updated
- **Schedule**: priority queue of failure events

## 53.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/quaternion>
#include <geom/matrix>
#include <geom/trajectory>
#include <vector>
#include <queue>
#include <print>
#include <cmath>
#include <functional>

namespace geom {

// SE(3) interpolation via screw motion
template <std::floating_point T>
struct pose {
    point<T, 3>    translation;
    quaternion<T>  rotation;

    auto operator<=>(const pose&) const = default;
};

template <std::floating_point T>
pose<T> interpolate_se3(const pose<T>& p0, const pose<T>& p1, T t) {
    T s = std::lerp(T{0}, T{1}, t);  // C++23 std::lerp
    return {
        .translation = p0.translation + (p1.translation - p0.translation) * s,
        .rotation    = slerp(p0.rotation, p1.rotation, s)
    };
}

// Spherical linear interpolation (slerp)
template <std::floating_point T>
quaternion<T> slerp(const quaternion<T>& q0, const quaternion<T>& q1, T t) {
    T cos_omega = dot(q0, q1);
    quaternion<T> q1_adj = q1;

    if (cos_omega < T{0}) {
        cos_omega = -cos_omega;
        q1_adj = -q1;
    }

    T omega = std::acos(std::clamp(cos_omega, T{-1}, T{1}));
    T sin_omega = std::sin(omega);

    if (sin_omega < std::numeric_limits<T>::epsilon()) {
        return quaternion<T>{
            std::lerp(q0.w(), q1_adj.w(), t),
            std::lerp(q0.x(), q1_adj.x(), t),
            std::lerp(q0.y(), q1_adj.y(), t),
            std::lerp(q0.z(), q1_adj.z(), t)
        }.normalized();
    }

    T a = std::sin((T{1} - t) * omega) / sin_omega;
    T b = std::sin(t * omega) / sin_omega;
    return quaternion<T>{
        a * q0.w() + b * q1_adj.w(),
        a * q0.x() + b * q1_adj.x(),
        a * q0.y() + b * q1_adj.y(),
        a * q0.z() + b * q1_adj.z()
    };
}

// Kinetic data structure for closest pair maintenance
template <std::floating_point T>
struct kds_certificate {
    int i, j;             // point indices
    T   failure_time;     // when certificate expires
    auto operator<=>(const kds_certificate& other) const {
        return failure_time <=> other.failure_time;
    }
};

template <std::floating_point T>
class kinetic_closest_pair {
    using pt = point<T, 2>;
    std::vector<pt> points_;
    std::vector<vec<T, 2>> velocities_;
    std::priority_queue<kds_certificate<T>,
                        std::vector<kds_certificate<T>>,
                        std::ranges::greater> cert_queue_;
    T current_time_{0};
    T min_distance_;
    std::pair<int, int> closest_;

    void recompute_certificates() {
        cert_queue_ = {};
        int n = static_cast<int>(points_.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                // Certificate: distance between points > current min
                auto dist = [&](T t) {
                    pt pi = points_[i] + velocities_[i] * t;
                    pt pj = points_[j] + velocities_[j] * t;
                    return distance(pi, pj);
                };

                // Find when dist(t) == min_distance (simplified linear motion)
                vec<T, 2> rel_v = velocities_[j] - velocities_[i];
                pt rel_p = points_[j] - points_[i];
                T a = dot(rel_v, rel_v);
                T b = T{2} * dot(rel_v, rel_p);
                T c = dot(rel_p, rel_p) - min_distance_ * min_distance_;

                T disc = b * b - T{4} * a * c;
                if (disc >= T{0} && a > T{0}) {
                    T t_fail = (-b + std::sqrt(disc)) / (T{2} * a);
                    if (t_fail > current_time_ + T{1e-12}) {
                        cert_queue_.push({i, j, t_fail + current_time_});
                    }
                }
            }
        }
    }

public:
    kinetic_closest_pair(
        std::vector<pt> pts,
        std::vector<vec<T, 2>> vels
    ) : points_(std::move(pts)), velocities_(std::move(vels)) {
        // Compute initial closest pair
        T best = std::numeric_limits<T>::max();
        for (size_t i = 0; i < points_.size(); ++i) {
            for (size_t j = i + 1; j < points_.size(); ++j) {
                T d = distance(points_[i], points_[j]);
                if (d < best) {
                    best = d;
                    closest_ = {static_cast<int>(i), static_cast<int>(j)};
                }
            }
        }
        min_distance_ = best;
        recompute_certificates();
    }

    void advance_to(T time) {
        // Move points
        T dt = time - current_time_;
        for (size_t i = 0; i < points_.size(); ++i) {
            points_[i] = points_[i] + velocities_[i] * dt;
        }
        current_time_ = time;

        // Process expired certificates
        while (!cert_queue_.empty() && cert_queue_.top().failure_time <= time) {
            auto cert = cert_queue_.top();
            cert_queue_.pop();
            // Recompute closest pair
            T best = std::numeric_limits<T>::max();
            int n = static_cast<int>(points_.size());
            for (int i = 0; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    T d = distance(points_[i], points_[j]);
                    if (d < best) {
                        best = d;
                        closest_ = {i, j};
                    }
                }
            }
            min_distance_ = best;
            recompute_certificates();
            break;  // simplified: one recomputation per advance
        }
    }

    auto closest_pair() const { return closest_; }
    T min_distance() const { return min_distance_; }
};

// Trajectory interpolation for polygonal paths
template <std::floating_point T>
class trajectory {
    std::vector<point<T, 2>> waypoints_;

public:
    explicit trajectory(std::vector<point<T, 2>> wps) : waypoints_(std::move(wps)) {}

    point<T, 2> evaluate(T t) const {
        if (waypoints_.empty()) return {};
        if (waypoints_.size() == 1) return waypoints_[0];

        T total_length = T{0};
        std::vector<T> cum_length;
        cum_length.push_back(T{0});
        for (size_t i = 1; i < waypoints_.size(); ++i) {
            total_length += distance(waypoints_[i - 1], waypoints_[i]);
            cum_length.push_back(total_length);
        }

        T target = t * total_length;
        for (size_t i = 1; i < waypoints_.size(); ++i) {
            if (target <= cum_length[i] + T{1e-12}) {
                T seg_t = (target - cum_length[i - 1]) /
                          (cum_length[i] - cum_length[i - 1]);
                return waypoints_[i - 1] + (waypoints_[i] - waypoints_[i - 1]) * seg_t;
            }
        }
        return waypoints_.back();
    }
};

} // namespace geom
```

## 53.5 Applications

- **Computer animation**: keyframe interpolation
- **Motion planning**: trajectory smoothing
- **Simulation**: event-driven physical simulation

## References

1. Basch, J., Guibas, L. J., Hershberger, J. Data structures for mobile data. *J. Algorithms* 31(1):1–28, 1999.
2. Guibas, L. J. Kinetic data structures. In *Handbook of Data Structures and Applications*, 2004.
3. Park, F. C., Ravani, B. Smooth invariant interpolation of rotations. *ACM Trans. Graphics* 16(3):277–295, 1997.
4. Shoemake, K. Animating rotation with quaternion curves. *Proc. SIGGRAPH*, 245–254, 1985.
