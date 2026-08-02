#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace geom {

template <scalar T>
class DHTransform {
public:
    using value_type = T;

    constexpr DHTransform(T a, T alpha, T d, T theta) noexcept
        : a_(a), alpha_(alpha), d_(d), theta_(theta) {}

    [[nodiscard]] constexpr T a() const noexcept { return a_; }
    [[nodiscard]] constexpr T alpha() const noexcept { return alpha_; }
    [[nodiscard]] constexpr T d() const noexcept { return d_; }
    [[nodiscard]] constexpr T theta() const noexcept { return theta_; }

    [[nodiscard]] constexpr Matrix<T, 4, 4> to_matrix() const noexcept {
        T ca = std::cos(alpha_);
        T sa = std::sin(alpha_);
        T ct = std::cos(theta_);
        T st = std::sin(theta_);
        Matrix<T, 4, 4> m;
        m(0, 0) = ct;   m(0, 1) = -st * ca;  m(0, 2) =  st * sa;  m(0, 3) = a_ * ct;
        m(1, 0) = st;   m(1, 1) =  ct * ca;  m(1, 2) = -ct * sa;  m(1, 3) = a_ * st;
        m(2, 0) = T{0}; m(2, 1) =  sa;        m(2, 2) =  ca;       m(2, 3) = d_;
        m(3, 0) = T{0}; m(3, 1) = T{0};       m(3, 2) = T{0};      m(3, 3) = T{1};
        return m;
    }

private:
    T a_, alpha_, d_, theta_;
};

template <scalar T>
std::vector<Point<T, 3>> forward_kinematics_dh(std::span<const DHTransform<T>> dh_params) {
    std::vector<Point<T, 3>> joint_positions;
    joint_positions.reserve(dh_params.size() + 1);
    Matrix<T, 4, 4> T_acc = Matrix<T, 4, 4>::identity();
    joint_positions.push_back(Point<T, 3>{});
    for (const auto& dh : dh_params) {
        T_acc = T_acc * dh.to_matrix();
        Point<T, 3> p{
            T_acc(0, 3),
            T_acc(1, 3),
            T_acc(2, 3)
        };
        joint_positions.push_back(p);
    }
    return joint_positions;
}

template <scalar T>
std::optional<std::pair<T, T>> inverse_kinematics_2link(
    const Point<T, 2>& base, T l1, T l2, const Point<T, 2>& target) {
    Vector<T, 2> diff(base, target);
    T d = diff.norm();
    if (d > l1 + l2 || d < std::abs(l1 - l2)) return std::nullopt;
    T cos_q2 = (d * d - l1 * l1 - l2 * l2) / (T{2} * l1 * l2);
    cos_q2 = std::clamp(cos_q2, T{-1}, T{1});
    T q2 = std::acos(cos_q2);
    T q1 = std::atan2(diff.y(), diff.x()) - std::atan2(l2 * std::sin(q2), l1 + l2 * cos_q2);
    return std::pair{q1, q2};
}

template <scalar T>
bool grasp_planarity(
    const std::vector<Point<T, 3>>& contact_points,
    const std::vector<Vector<T, 3>>& contact_normals) {
    if (contact_points.size() != contact_normals.size() || contact_points.empty())
        return false;
    size_t n = contact_points.size();
    Matrix<T, 3, 3> M{};
    for (size_t i = 0; i < n; ++i) {
        const auto& p = contact_points[i];
        const auto& f = contact_normals[i];
        M(0, 0) += f.x() * f.x();
        M(0, 1) += f.x() * f.y();
        M(0, 2) += f.x() * f.z();
        M(1, 0) += f.y() * f.x();
        M(1, 1) += f.y() * f.y();
        M(1, 2) += f.y() * f.z();
        M(2, 0) += f.z() * f.x();
        M(2, 1) += f.z() * f.y();
        M(2, 2) += f.z() * f.z();
        Vector<T, 3> moment = cross(Vector<T, 3>(p - Point<T, 3>{}), f);
        Vector<T, 3> f_flat{f.x(), f.y(), f.z()};
    }
    (void)M;
    T min_dot = std::numeric_limits<T>::max();
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            T dot = contact_normals[i].dot(contact_normals[j]);
            if (dot < min_dot) min_dot = dot;
        }
    }
    if (n >= 3) {
        std::vector<Vector<T, 3>> forces;
        for (size_t i = 0; i < n; ++i)
            forces.push_back(contact_normals[i]);
        return std::abs(min_dot) < T{0.9};
    }
    return false;
}

template <scalar T>
std::optional<std::vector<T>> jacobian_transpose_ik(
    const std::vector<Matrix<T, 4, 4>>& joint_transforms,
    const Point<T, 3>& target_pos,
    size_t dof, T tol, size_t max_iters) {
    if (joint_transforms.size() < dof) return std::nullopt;
    std::vector<T> angles(dof, T{0});
    std::vector<Point<T, 3>> origins(dof);
    std::vector<Vector<T, 3>> axes(dof);
    for (size_t iter = 0; iter < max_iters; ++iter) {
        Matrix<T, 4, 4> T_total = Matrix<T, 4, 4>::identity();
        for (size_t i = 0; i < dof; ++i)
            T_total = T_total * joint_transforms[i];
        Point<T, 3> end_effector{T_total(0, 3), T_total(1, 3), T_total(2, 3)};
        Vector<T, 3> error(target_pos, end_effector);
        T err_norm = error.norm();
        if (err_norm < tol) {
            return angles;
        }
        for (size_t i = 0; i < dof; ++i) {
            Matrix<T, 4, 4> T_i = Matrix<T, 4, 4>::identity();
            for (size_t j = 0; j <= i; ++j)
                T_i = T_i * joint_transforms[j];
            origins[i] = Point<T, 3>{T_i(0, 3), T_i(1, 3), T_i(2, 3)};
            axes[i] = Vector<T, 3>{T_i(0, 2), T_i(1, 2), T_i(2, 2)};
        }
        for (size_t i = 0; i < dof; ++i) {
            Vector<T, 3> J_col = cross(axes[i], Vector<T, 3>(origins[i], end_effector));
            T alpha = error.dot(J_col) / (J_col.squared_norm() + T{1e-6});
            angles[i] += alpha;
        }
    }
    Matrix<T, 4, 4> T_total = Matrix<T, 4, 4>::identity();
    for (size_t i = 0; i < dof; ++i)
        T_total = T_total * joint_transforms[i];
    Point<T, 3> end_effector{T_total(0, 3), T_total(1, 3), T_total(2, 3)};
    if (end_effector.distance(target_pos) < tol)
        return angles;
    return std::nullopt;
}

} // namespace geom
