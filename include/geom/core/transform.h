#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>
#include <array>
#include <cmath>

namespace geom {

template <scalar T>
class Transform {
public:
  virtual ~Transform() = default;
  [[nodiscard]] virtual Point<T, 2> apply(const Point<T, 2>& p) const = 0;
};

template <scalar T>
class Translation : public Transform<T> {
  Vector<T, 2> offset_;
public:
  explicit constexpr Translation(const Vector<T, 2>& offset) noexcept : offset_(offset) {}
  [[nodiscard]] constexpr Point<T, 2> apply(const Point<T, 2>& p) const override {
    return p + offset_;
  }
};

template <scalar T>
class Rotation : public Transform<T> {
  T angle_;
  T cos_a_;
  T sin_a_;

public:
  explicit constexpr Rotation(T angle) noexcept
      : angle_(angle), cos_a_(std::cos(angle)), sin_a_(std::sin(angle)) {}

  [[nodiscard]] constexpr T angle() const noexcept { return angle_; }

  [[nodiscard]] constexpr Point<T, 2> apply(const Point<T, 2>& p) const override {
    return Point<T, 2>{
        cos_a_ * p.x() - sin_a_ * p.y(),
        sin_a_ * p.x() + cos_a_ * p.y()};
  }
};

template <scalar T>
class Scaling : public Transform<T> {
  T sx_, sy_;
public:
  explicit constexpr Scaling(T s) noexcept : sx_(s), sy_(s) {}
  constexpr Scaling(T sx, T sy) noexcept : sx_(sx), sy_(sy) {}
  [[nodiscard]] constexpr Point<T, 2> apply(const Point<T, 2>& p) const override {
    return Point<T, 2>{sx_ * p.x(), sy_ * p.y()};
  }
};

template <scalar T>
class AffineTransform : public Transform<T> {
  Matrix<T, 3, 3> mat_;

public:
  explicit constexpr AffineTransform(const Matrix<T, 3, 3>& mat) noexcept : mat_(mat) {}

  static constexpr AffineTransform identity() noexcept {
    return AffineTransform(Matrix<T, 3, 3>::identity());
  }

  static constexpr AffineTransform translate(const Vector<T, 2>& v) noexcept {
    auto m = Matrix<T, 3, 3>::identity();
    m(0, 2) = v.x();
    m(1, 2) = v.y();
    return AffineTransform(m);
  }

  static constexpr AffineTransform rotate(T angle) noexcept {
    T c = std::cos(angle);
    T s = std::sin(angle);
    auto m = Matrix<T, 3, 3>::identity();
    m(0, 0) = c; m(0, 1) = -s;
    m(1, 0) = s; m(1, 1) = c;
    return AffineTransform(m);
  }

  static constexpr AffineTransform scale(T sx, T sy) noexcept {
    auto m = Matrix<T, 3, 3>::identity();
    m(0, 0) = sx;
    m(1, 1) = sy;
    return AffineTransform(m);
  }

  [[nodiscard]] constexpr Point<T, 2> apply(const Point<T, 2>& p) const override {
    T w = mat_(2, 0) * p.x() + mat_(2, 1) * p.y() + mat_(2, 2);
    if (approx_zero(w)) return p;
    return Point<T, 2>{
        (mat_(0, 0) * p.x() + mat_(0, 1) * p.y() + mat_(0, 2)) / w,
        (mat_(1, 0) * p.x() + mat_(1, 1) * p.y() + mat_(1, 2)) / w};
  }

  [[nodiscard]] constexpr AffineTransform then(const AffineTransform& other) const noexcept {
    return AffineTransform(mat_ * other.mat_);
  }

  [[nodiscard]] constexpr const Matrix<T, 3, 3>& matrix() const noexcept { return mat_; }
};

template <scalar T>
class Transform3D {
  Matrix<T, 4, 4> mat_;

public:
  explicit constexpr Transform3D(const Matrix<T, 4, 4>& mat) noexcept : mat_(mat) {}

  static constexpr Transform3D identity() noexcept {
    return Transform3D(Matrix<T, 4, 4>::identity());
  }

  static constexpr Transform3D translate(const Vector<T, 3>& v) noexcept {
    auto m = Matrix<T, 4, 4>::identity();
    m(0, 3) = v.x(); m(1, 3) = v.y(); m(2, 3) = v.z();
    return Transform3D(m);
  }

  static constexpr Transform3D rotate_x(T angle) noexcept {
    T c = std::cos(angle), s = std::sin(angle);
    auto m = Matrix<T, 4, 4>::identity();
    m(1, 1) = c; m(1, 2) = -s;
    m(2, 1) = s; m(2, 2) = c;
    return Transform3D(m);
  }

  static constexpr Transform3D rotate_y(T angle) noexcept {
    T c = std::cos(angle), s = std::sin(angle);
    auto m = Matrix<T, 4, 4>::identity();
    m(0, 0) = c; m(0, 2) = s;
    m(2, 0) = -s; m(2, 2) = c;
    return Transform3D(m);
  }

  static constexpr Transform3D rotate_z(T angle) noexcept {
    T c = std::cos(angle), s = std::sin(angle);
    auto m = Matrix<T, 4, 4>::identity();
    m(0, 0) = c; m(0, 1) = -s;
    m(1, 0) = s; m(1, 1) = c;
    return Transform3D(m);
  }

  static constexpr Transform3D scale(T sx, T sy, T sz) noexcept {
    auto m = Matrix<T, 4, 4>::identity();
    m(0, 0) = sx; m(1, 1) = sy; m(2, 2) = sz;
    return Transform3D(m);
  }

  [[nodiscard]] constexpr Point<T, 3> apply(const Point<T, 3>& p) const noexcept {
    T w = mat_(3, 0) * p.x() + mat_(3, 1) * p.y() + mat_(3, 2) * p.z() + mat_(3, 3);
    if (approx_zero(w)) return p;
    return Point<T, 3>{
        (mat_(0, 0) * p.x() + mat_(0, 1) * p.y() + mat_(0, 2) * p.z() + mat_(0, 3)) / w,
        (mat_(1, 0) * p.x() + mat_(1, 1) * p.y() + mat_(1, 2) * p.z() + mat_(1, 3)) / w,
        (mat_(2, 0) * p.x() + mat_(2, 1) * p.y() + mat_(2, 2) * p.z() + mat_(2, 3)) / w};
  }

  [[nodiscard]] constexpr Vector<T, 3> apply_vector(const Vector<T, 3>& v) const noexcept {
    return Vector<T, 3>{
        mat_(0, 0) * v.x() + mat_(0, 1) * v.y() + mat_(0, 2) * v.z(),
        mat_(1, 0) * v.x() + mat_(1, 1) * v.y() + mat_(1, 2) * v.z(),
        mat_(2, 0) * v.x() + mat_(2, 1) * v.y() + mat_(2, 2) * v.z()};
  }

  [[nodiscard]] constexpr Transform3D then(const Transform3D& other) const noexcept {
    return Transform3D(mat_ * other.mat_);
  }

  [[nodiscard]] constexpr Transform3D inverse() const noexcept {
    return Transform3D(mat_.inverse());
  }
};

using Transform2f = AffineTransform<float>;
using Transform2d = AffineTransform<double>;
using Transform3Df = Transform3D<float>;
using Transform3Dd = Transform3D<double>;

} // namespace geom
