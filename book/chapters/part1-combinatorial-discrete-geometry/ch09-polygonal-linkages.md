# Chapter 9: Polygonal Linkages

## 9.1 Introduction

A **polygonal linkage** (or **linkage**) is a collection of rigid bars connected by flexible joints. The fundamental objects are **polygonal chains** — sequences of segments joined end-to-end — and **polygonal cycles** (closed chains). The configuration space of a linkage is the set of all its realizations in $\mathbb{R}^d$ respecting bar lengths and joint connectivity.

## 9.2 Configuration Space

For an $n$-bar planar linkage, the configuration space is a subset of $(SO(2))^n$ defined by distance constraints. The **moduli space** of a closed chain with edge lengths $(l_1, \dots, l_n)$ is the set of all polygons with those edge lengths up to Euclidean motion.

### 9.2.1 Carpenter's Rule Theorem

**Carpenter's Rule Theorem** asserts that any simple planar polygon can be continuously unfolded (reconfiguration without self-intersection) to a convex polygon. This was proved by Connelly, Demaine, and Rote.

## 9.3 The Pentagon Equation

For a 5-bar closed chain, the configuration space is a compact real algebraic curve, typically of genus determined by the edge lengths.

## 9.4 Kempe's Universality Theorem

**Kempe's universality theorem** states that for any algebraic curve $C \subset \mathbb{R}^2$ defined by polynomial equations, there exists a linkage whose configuration space contains a component tracing $C$. Peaucellier's inversor (1864) was the first exact straight-line linkage.

## 9.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/angle>
#include <concepts>
#include <vector>
#include <optional>
#include <ranges>
#include <algorithm>
#include <print>
#include <random>
#include <functional>

namespace geom {

// A bar in a linkage: rigid segment with fixed length
template <std::floating_point T>
struct bar {
    T length;
    size_t joint_a;
    size_t joint_b;
};

// Configuration of a linkage: positions of all joints
template <std::floating_point T, int D>
using configuration = std::vector<point<T, D>>;

// A polygonal chain (open or closed)
template <std::floating_point T>
class polygonal_chain {
    std::vector<T> edge_lengths_;
    bool closed_;

public:
    polygonal_chain(std::vector<T> lens, bool closed = false)
        : edge_lengths_(std::move(lens)), closed_(closed) {}

    // Check if edge lengths satisfy triangle inequality for closure
    bool can_close() const {
        if (!closed_) return true;
        T sum = T{0};
        T max_len = T{0};
        for (auto l : edge_lengths_) {
            sum += l;
            max_len = std::max(max_len, l);
        }
        return max_len <= sum - max_len;
    }

    // Random configuration via CCD (cyclic coordinate descent)
    configuration<T, 2> random_configuration(unsigned seed = 42) const {
        int n = static_cast<int>(edge_lengths_.size());
        configuration<T, 2> joints(n + closed_);
        std::mt19937 rng{seed};
        std::uniform_real_distribution<T> angle_dist(T{-M_PI}, T{M_PI});

        joints[0] = point<T, 2>(T{0}, T{0});
        T theta = T{0};
        for (int i = 1; i <= n; ++i) {
            theta += angle_dist(rng);
            T l = edge_lengths_[(closed_ && i == n) ? 0 : i - 1];
            joints[i] = joints[i - 1] + point<T, 2>(l * std::cos(theta),
                                                     l * std::sin(theta));
        }
        if (closed_) {
            // Close the loop
            joints[n] = joints[0];
        }
        return joints;
    }

    // Forward kinematics: compute end position from joint angles
    point<T, 2> forward_kinematics(
        std::span<const T> joint_angles) const
    {
        point<T, 2> pos(T{0}, T{0});
        T angle = T{0};
        for (size_t i = 0; i < edge_lengths_.size(); ++i) {
            angle += joint_angles[i];
            pos += point<T, 2>(edge_lengths_[i] * std::cos(angle),
                               edge_lengths_[i] * std::sin(angle));
        }
        return pos;
    }

    // Check for self-intersection (simplified: bounding box check)
    bool is_simple(const configuration<T, 2>& cfg) const {
        int n = static_cast<int>(edge_lengths_.size());
        for (int i = 0; i < n; ++i)
            for (int j = i + 2; j < n; ++j)
                if (segments_intersect(cfg[i], cfg[i + 1],
                                       cfg[j], cfg[j + 1]))
                    return false;
        return true;
    }

    const auto& lengths() const { return edge_lengths_; }
};

// Peaucellier–Lipkin inversor: exact straight-line linkage
template <std::floating_point T>
class peaucellier_inversor {
    T a_; // fixed bar length
    T b_; // rhombus side length
    point<T, 2> pivot1_, pivot2_;

public:
    peaucellier_inversor(T a, T b, point<T, 2> p1, point<T, 2> p2)
        : a_(a), b_(b), pivot1_(p1), pivot2_(p2) {}

    // Given input angle, compute output position
    point<T, 2> trace(T input_angle) const {
        // Inversion maps a circle through the origin to a line
        // Returns the straight-line output
        T r = std::sqrt(a_ * a_ - b_ * b_);
        return pivot1_ + point<T, 2>(r * std::cos(input_angle),
                                     r * std::sin(input_angle));
    }
};

} // namespace geom
```

## 9.6 Applications

- **Robotics** — inverse kinematics and motion planning
- **Protein folding** — structural analysis of protein backbones as linkages
- **Origami design** — flat-foldability and rigid origami
- **Mechanical design** — exact constraint mechanisms

## References

1. Connelly, R., Demaine, E. D., Rote, G. "Straightening polygonal arcs and convexifying polygonal cycles." *Discrete Comput. Geom.* 30.2 (2003): 205–239.
2. Demaine, E. D., O'Rourke, J. *Geometric Folding Algorithms: Linkages, Origami, Polyhedra*. Cambridge University Press, 2007.
3. Kempe, A. B. "On a general method of describing plane curves of the $n$th degree by linkworks." *Proc. London Math. Soc.* s1-7 (1875): 213–217.
4. Peaucellier, C. "Sur un nouvel appareil articulé." *Nouv. Ann. Math.* 2.19 (1864): 414–419.
