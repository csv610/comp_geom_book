#pragma once

#include <geom/core/point.h>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
struct RevoluteJoint {
    T angle{};
    T link_length{};

    constexpr RevoluteJoint() = default;
    constexpr RevoluteJoint(T a, T l) noexcept : angle(a), link_length(l) {}
};

template <scalar T>
class Linkage {
public:
    using value_type = T;

    Linkage() = default;

    [[nodiscard]] size_t add_joint(Point<T, 2> position) {
        joints_.push_back(position);
        return joints_.size() - 1;
    }

    [[nodiscard]] size_t add_link(size_t joint_a, size_t joint_b, T length) {
        Link link{joint_a, joint_b, length};
        links_.push_back(link);
        return links_.size() - 1;
    }

    [[nodiscard]] constexpr const auto& joints() const noexcept { return joints_; }
    [[nodiscard]] constexpr const auto& links() const noexcept { return links_; }

    [[nodiscard]] std::vector<Point<T, 2>> forward_kinematics(
        std::span<const T> joint_angles) const
    {
        if (joint_angles.empty() || links_.empty())
            return joints_;

        std::vector<Point<T, 2>> positions;
        positions.reserve(links_.size() + 1);

        // Start from the first joint of the first link
        positions.push_back(joints_[links_[0].a]);

        T cumulative_angle = T{0};
        for (size_t i = 0; i < links_.size() && i < joint_angles.size(); ++i) {
            cumulative_angle += joint_angles[i];
            T x = positions.back().x() + links_[i].length * std::cos(cumulative_angle);
            T y = positions.back().y() + links_[i].length * std::sin(cumulative_angle);
            positions.emplace_back(x, y);
        }

        return positions;
    }

    [[nodiscard]] std::optional<std::vector<T>> inverse_kinematics(
        const Point<T, 2>& target,
        const Point<T, 2>& base) const
    {
        // Solve 2-link IK using law of cosines
        if (links_.size() < 2) return std::nullopt;

        T L1 = links_[0].length;
        T L2 = links_[1].length;

        T dx = target.x() - base.x();
        T dy = target.y() - base.y();
        T D = std::sqrt(dx * dx + dy * dy);

        // Check reachability
        if (D > L1 + L2 || D < std::abs(L1 - L2))
            return std::nullopt;

        // Elbow angle (θ2)
        T cos_theta2 = (dx * dx + dy * dy - L1 * L1 - L2 * L2) / (T{2} * L1 * L2);
        cos_theta2 = std::clamp(cos_theta2, T{-1}, T{1});
        T theta2 = std::acos(cos_theta2);

        // Shoulder angle (θ1)
        T theta1 = std::atan2(dy, dx) -
                    std::atan2(L2 * std::sin(theta2), L1 + L2 * std::cos(theta2));

        return std::vector<T>{theta1, theta2};
    }

private:
    struct Link {
        size_t a;
        size_t b;
        T length;
    };

    std::vector<Point<T, 2>> joints_;
    std::vector<Link> links_;
};

template <scalar T>
[[nodiscard]] std::vector<Point<T, 2>> peaucellier_linkage(T link_length) {
    // Peaucellier-Lipkin inversor: an 8-bar linkage that converts
    // circular motion into exact straight-line motion.
    //
    // Configuration with all bars equal to link_length:
    //   O, O'  – fixed pivots
    //   Q      – floating joint where both cranks meet
    //   R, P, S – rhombus vertices
    //
    // Returns 6 joint positions: O, O', Q, R, P, S
    T L = link_length;
    T sqrt3 = std::sqrt(T{3});

    Point<T, 2> O{T{0}, T{0}};
    Point<T, 2> O_prime{L, T{0}};

    // Q at the equilateral intersection of the two cranks
    Point<T, 2> Q{L / T{2}, L * sqrt3 / T{2}};

    // Rhombus QRPS (all sides L). QR is one diagonal, PS the other.
    // With Q fixed, the rhombus is oriented so the center is at (L/2, 0).
    Point<T, 2> center{L / T{2}, T{0}};

    // Half-diagonal lengths
    T half_diag_QR = L * sqrt3 / T{2};
    T half_diag_PS = L / T{2};

    // R is opposite Q along one diagonal
    Point<T, 2> R{L / T{2}, -half_diag_QR};

    // P and S are along the other diagonal (horizontal)
    Point<T, 2> P{center.x() + half_diag_PS, center.y()};
    Point<T, 2> S{center.x() - half_diag_PS, center.y()};

    return {O, O_prime, Q, R, P, S};
}

template <scalar T>
using Linkage2 = Linkage<T>;

using Linkage2f = Linkage2<float>;
using Linkage2d = Linkage2<double>;

} // namespace geom
