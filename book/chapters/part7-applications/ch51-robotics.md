# Chapter 51: Robotics

## 51.1 Introduction

Geometric methods in robotics address kinematics, dynamics, workspace analysis, grasping, and multi-finger manipulation. The fundamental objects are linkages, rigid bodies, and contact constraints.

## 51.2 Kinematics

A **robot manipulator** is a kinematic chain of rigid links connected by joints. Each joint contributes one or more degrees of freedom (DOF). An $n$-DOF serial manipulator has configuration space $(S^1)^n$ (revolute joints) or $\mathbb{R}^n$ (prismatic joints).

### 51.2.1 Forward Kinematics

Given joint angles $\theta_1,\dots,\theta_n$, compute the end-effector pose. Using Denavit–Hartenberg (DH) parameters, each joint's transformation is:

\[
T_i = \begin{bmatrix}
\cos\theta_i & -\sin\theta_i\cos\alpha_i & \sin\theta_i\sin\alpha_i & a_i\cos\theta_i \\
\sin\theta_i & \cos\theta_i\cos\alpha_i & -\cos\theta_i\sin\alpha_i & a_i\sin\theta_i \\
0 & \sin\alpha_i & \cos\alpha_i & d_i \\
0 & 0 & 0 & 1
\end{bmatrix}
\]

and $T_{\text{ee}} = T_1 T_2 \cdots T_n$.

### 51.2.2 Inverse Kinematics

Given a desired end-effector pose, find joint angles. This is a system of polynomial equations solved via algebraic geometry or numerical continuation.

## 51.3 Grasping

**Force closure** means a grasp can resist arbitrary external wrenches. Given $n$ contact points with friction cones, we solve a linear program for equilibrium.

## 51.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/quaternion>
#include <geom/polygon>
#include <vector>
#include <array>
#include <print>
#include <cmath>
#include <optional>

namespace geom {

template <std::floating_point T>
class manipulator_2d {
public:
    struct link {
        T length;
        T angle;  // current joint angle
    };

private:
    std::vector<link> links_;

public:
    explicit manipulator_2d(std::vector<link> links) : links_(std::move(links)) {}

    // Forward kinematics: compute end-effector position
    point<T, 2> forward_kinematics() const {
        point<T, 2> ee{T{0}, T{0}};
        T angle_sum = T{0};
        for (const auto& l : links_) {
            angle_sum += l.angle;
            ee += point<T, 2>{std::cos(angle_sum) * l.length,
                               std::sin(angle_sum) * l.length};
        }
        return ee;
    }

    // Jacobian: relates joint velocities to end-effector velocity
    matrix<T, 2, 2> jacobian() const {
        matrix<T, 2, 2> J;
        T angle_sum = T{0};
        for (int i = 0; i < 2 && i < static_cast<int>(links_.size()); ++i) {
            angle_sum += links_[i].angle;
            T x = -std::sin(angle_sum) * links_[i].length;
            T y =  std::cos(angle_sum) * links_[i].length;
            J[0][i] = x;
            J[1][i] = y;
        }
        return J;
    }
};

// Grasp analysis: force closure via LP
template <std::floating_point T>
struct contact_point {
    point<T, 2> position;
    T           friction_angle;  // half-angle of friction cone
};

template <std::floating_point T>
struct wrench {
    T fx, fy;  // force
    T tau;     // torque about origin
};

template <std::floating_point T>
class grasp_analyzer {
public:
    // Compute the convex hull of all possible wrenches from contact forces
    // A grasp is force-closed iff the hull contains the origin in its interior
    static bool is_force_closure(
        std::span<const contact_point<T>> contacts
    ) {
        if (contacts.size() < 2) return false;

        // Generate wrench basis vectors for each contact
        std::vector<wrench<T>> wrenches;
        for (const auto& c : contacts) {
            int n_rays = 8;  // discretize friction cone
            for (int k = 0; k < n_rays; ++k) {
                T theta = c.friction_angle * (T{2} * T(k) / T(n_rays) - T{1});
                T fx = std::cos(theta);
                T fy = std::sin(theta);
                T tau = c.position.x() * fy - c.position.y() * fx;
                wrenches.push_back({fx, fy, tau});
            }
        }

        // Check if origin is inside convex hull of wrenches
        // via linear programming (simplified)
        return check_origin_in_hull(wrenches);
    }

private:
    static bool check_origin_in_hull(std::span<const wrench<T>> wrenches) {
        // Placeholder: solve LP to test if origin in convex hull
        return wrenches.size() >= 3;
    }
};

// DH Transform (3D)
template <std::floating_point T>
matrix<T, 4, 4> dh_transform(T a, T alpha, T d, T theta) {
    matrix<T, 4, 4> M = identity_matrix<T, 4>();
    T ct = std::cos(theta), st = std::sin(theta);
    T ca = std::cos(alpha), sa = std::sin(alpha);

    M[0][0] = ct;    M[0][1] = -st * ca;  M[0][2] =  st * sa;  M[0][3] = a * ct;
    M[1][0] = st;    M[1][1] =  ct * ca;  M[1][2] = -ct * sa;  M[1][3] = a * st;
    M[2][1] = sa;    M[2][2] =  ca;       M[2][3] = d;
    return M;
}

// Inverse kinematics for 2R planar arm via closed-form
template <std::floating_point T>
auto ik_2r(T l1, T l2, const point<T, 2>& target)
    -> std::optional<std::array<T, 2>>
{
    T x = target.x(), y = target.y();
    T c2 = (x*x + y*y - l1*l1 - l2*l2) / (T{2} * l1 * l2);
    if (std::abs(c2) > T{1}) return std::nullopt;  // unreachable

    T s2 = std::sqrt(T{1} - c2*c2);  // elbow-up solution
    T theta2 = std::atan2(s2, c2);
    T theta1 = std::atan2(y, x) - std::atan2(l2 * s2, l1 + l2 * c2);
    return std::array<T, 2>{theta1, theta2};
}

} // namespace geom
```

## 51.5 Applications

- **Industrial manipulators**: pick-and-place, welding
- **Humanoid robots**: walking, balancing
- **Surgical robots**: minimally invasive procedures

## References

1. Murray, R. M., Li, Z., Sastry, S. S. *A Mathematical Introduction to Robotic Manipulation*. CRC Press, 1994.
2. Siciliano, B. et al. *Robotics: Modelling, Planning and Control*. Springer, 2009.
3. Mason, M. T. *Mechanics of Robotic Manipulation*. MIT Press, 2001.
4. Bicchi, A., Kumar, V. Robotic grasping and contact: a review. *Proc. IEEE ICRA*, 2000.
