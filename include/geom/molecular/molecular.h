#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>
#include <geom/core/transform.h>
#include <geom/core/bbox.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <vector>

namespace geom {

template <scalar T>
class ProteinChain {
  struct Residue {
    Point<T, 3> ca_pos;
    Point<T, 3> c_pos;
    Point<T, 3> n_pos;
  };
  std::vector<Residue> residues_;

public:
  using value_type = T;

  void add_residue(const Point<T, 3>& ca_pos, const Point<T, 3>& c_pos,
                   const Point<T, 3>& n_pos) {
    residues_.push_back({ca_pos, c_pos, n_pos});
  }

  [[nodiscard]] size_t size() const noexcept { return residues_.size(); }
  [[nodiscard]] const auto& residues() const noexcept { return residues_; }

  [[nodiscard]] std::vector<std::pair<T, T>> phi_psi_angles() const {
    std::vector<std::pair<T, T>> angles;
    if (residues_.size() < 3) return angles;
    for (size_t i = 1; i + 1 < residues_.size(); ++i) {
      const auto& prev = residues_[i - 1];
      const auto& cur  = residues_[i];
      const auto& next = residues_[i + 1];
      Vector<T, 3> n_i   = cur.n_pos;
      Vector<T, 3> ca_i  = cur.ca_pos;
      Vector<T, 3> c_i   = cur.c_pos;
      Vector<T, 3> c_im1 = prev.c_pos;

      Vector<T, 3> b1 = n_i - c_im1;
      Vector<T, 3> b2 = ca_i - n_i;
      Vector<T, 3> b3 = c_i - ca_i;
      Vector<T, 3> b4 = next.n_pos - c_i;

      auto dihedral = [](const Vector<T, 3>& a, const Vector<T, 3>& b,
                         const Vector<T, 3>& c) -> T {
        Vector<T, 3> ab = cross(a, b);
        Vector<T, 3> bc = cross(b, c);
        T x = ab.dot(bc);
        T y = cross(ab, bc).dot(b / b.norm());
        return std::atan2(y, x);
      };

      T phi = dihedral(b1, b2, b3);
      T psi = dihedral(b2, b3, b4);
      angles.emplace_back(phi, psi);
    }
    return angles;
  }

  [[nodiscard]] std::vector<T> compute_sasa(T probe_radius, size_t num_sphere_points) const {
    if (residues_.empty()) return {};
    std::vector<Point<T, 3>> sphere_points = generate_sphere_points(num_sphere_points);
    std::vector<T> sasa_vals;
    sasa_vals.reserve(residues_.size());
    for (size_t ri = 0; ri < residues_.size(); ++ri) {
      size_t exposed = 0;
      for (const auto& sp : sphere_points) {
        Point<T, 3> test_pt = residues_[ri].ca_pos +
          Vector<T, 3>(residues_[ri].ca_pos,
                       residues_[ri].ca_pos + Vector<T, 3>(sp)) * probe_radius;
        bool occluded = false;
        for (size_t rj = 0; rj < residues_.size(); ++rj) {
          if (rj == ri) continue;
          T dist = test_pt.distance(residues_[rj].ca_pos);
          if (dist < T{2} * probe_radius) {
            occluded = true;
            break;
          }
        }
        if (!occluded) ++exposed;
      }
      T area = T{4} * T(std::numbers::pi) * probe_radius * probe_radius;
      sasa_vals.push_back(area * T(exposed) / T(num_sphere_points));
    }
    return sasa_vals;
  }

private:
  static std::vector<Point<T, 3>> generate_sphere_points(size_t n) {
    std::vector<Point<T, 3>> pts;
    pts.reserve(n);
    for (size_t i = 0; i < n; ++i) {
      T theta = T(2) * T(std::numbers::pi) * T(i) / T(n);
      T phi = std::acos(T{1} - T{2} * T(i + 1) / T(n + 1));
      pts.emplace_back(
          std::sin(phi) * std::cos(theta),
          std::sin(phi) * std::sin(theta),
          std::cos(phi));
    }
    return pts;
  }
};

template <scalar T>
[[nodiscard]] Transform3D<T> kabsch_alignment(
    std::span<const Point<T, 3>> mobile,
    std::span<const Point<T, 3>> target) {
  size_t n = std::min(mobile.size(), target.size());
  if (n == 0) return Transform3D<T>::identity();
  Vector<T, 3> centroid_mob, centroid_tgt;
  for (size_t i = 0; i < n; ++i) {
    centroid_mob += Vector<T, 3>(mobile[i]);
    centroid_tgt += Vector<T, 3>(target[i]);
  }
  centroid_mob /= T(n);
  centroid_tgt /= T(n);

  Matrix<T, 3, 3> cov;
  for (size_t i = 0; i < n; ++i) {
    Vector<T, 3> dm = Vector<T, 3>(mobile[i]) - centroid_mob;
    Vector<T, 3> dt = Vector<T, 3>(target[i]) - centroid_tgt;
    for (size_t r = 0; r < 3; ++r)
      for (size_t c = 0; c < 3; ++c)
        cov(r, c) += dm[r] * dt[c];
  }

  auto [u, s, vt] = svd3(cov);
  Matrix<T, 3, 3> d = Matrix<T, 3, 3>::identity();
  if ((u * vt).determinant() < T{0})
    d(2, 2) = T{-1};

  Matrix<T, 3, 3> rot = u * d * vt;
  Matrix<T, 4, 4> tfm = Matrix<T, 4, 4>::identity();
  for (size_t r = 0; r < 3; ++r)
    for (size_t c = 0; c < 3; ++c)
      tfm(r, c) = rot(r, c);
  Vector<T, 3> trans = centroid_tgt - rot * centroid_mob;
  tfm(0, 3) = trans.x();
  tfm(1, 3) = trans.y();
  tfm(2, 3) = trans.z();
  return Transform3D<T>(tfm);
}

template <scalar T>
[[nodiscard]] T rmsd(const std::vector<Point<T, 3>>& a,
                     const std::vector<Point<T, 3>>& b) {
  size_t n = std::min(a.size(), b.size());
  if (n == 0) return T{0};
  T sum_sq = T{0};
  for (size_t i = 0; i < n; ++i)
    sum_sq += a[i].squared_distance(b[i]);
  return std::sqrt(sum_sq / T(n));
}

template <scalar T>
[[nodiscard]] std::vector<std::string> dssp_secondary_structure(
    const std::vector<Point<T, 3>>& ca_positions,
    const std::vector<Point<T, 3>>& n_positions) {
  size_t n = std::min(ca_positions.size(), n_positions.size());
  std::vector<std::string> ss(n, "C");
  if (n < 5) return ss;
  for (size_t i = 2; i + 2 < n; ++i) {
    T d14 = ca_positions[i].distance(ca_positions[i + 3]);
    bool helix = d14 < T{7.0};
    if (helix) {
      T d15 = ca_positions[i].distance(ca_positions[i + 4]);
      if (d15 < T{6.5})
        ss[i] = "H";
      else
        ss[i] = "G";
    }
  }
  for (size_t i = 0; i + 1 < n; ++i) {
    for (size_t j = i + 3; j < n; ++j) {
      T o = Vector<T, 3>(n_positions[i], n_positions[j]).dot(
                Vector<T, 3>(ca_positions[i], ca_positions[j]));
      T en = n_positions[i].distance(n_positions[j]);
      T ec = ca_positions[i].distance(ca_positions[j]);
      if (std::abs(o / (en * ec)) > T{0.5}) {
        for (size_t k = i + 1; k < j; ++k)
          if (ss[k] == "C") ss[k] = "E";
      }
    }
  }
  return ss;
}

namespace detail {

template <scalar T>
struct SVD3Result {
  Matrix<T, 3, 3> u;
  std::array<T, 3> s;
  Matrix<T, 3, 3> vt;
};

template <scalar T>
[[nodiscard]] SVD3Result<T> svd3(const Matrix<T, 3, 3>& a) {
  Matrix<T, 3, 3> at = a.transpose();
  Matrix<T, 3, 3> ata = at * a;
  auto [eigvals, eigvecs] = symmetric_eigen3(ata);
  std::array<size_t, 3> idx{0, 1, 2};
  std::ranges::sort(idx, [&](size_t i, size_t j) {
    return eigvals[i] > eigvals[j];
  });
  std::array<T, 3> s;
  for (size_t k = 0; k < 3; ++k)
    s[k] = std::sqrt(std::max(eigvals[idx[k]], T{0}));
  Matrix<T, 3, 3> v;
  for (size_t k = 0; k < 3; ++k)
    for (size_t r = 0; r < 3; ++r)
      v(r, k) = eigvecs(r, idx[k]);
  Matrix<T, 3, 3> u;
  for (size_t r = 0; r < 3; ++r)
    for (size_t c = 0; c < 3; ++c) {
      u(r, c) = T{0};
      for (size_t k = 0; k < 3; ++k)
        if (s[k] > epsilon<T>)
          u(r, c) += a(r, k) * v(k, c) / s[k];
    }
  return {u, s, v.transpose()};
}

template <scalar T>
[[nodiscard]] std::pair<std::array<T, 3>, Matrix<T, 3, 3>>
symmetric_eigen3(const Matrix<T, 3, 3>& m) {
  std::array<T, 3> eigvals{T{1}, T{1}, T{1}};
  Matrix<T, 3, 3> eigvecs = Matrix<T, 3, 3>::identity();
  Matrix<T, 3, 3> a = m;
  for (int iter = 0; iter < 50; ++iter) {
    size_t p = 0, q = 1;
    T max_off = std::abs(a(0, 1));
    for (size_t i = 0; i < 3; ++i)
      for (size_t j = i + 1; j < 3; ++j)
        if (std::abs(a(i, j)) > max_off) { max_off = std::abs(a(i, j)); p = i; q = j; }
    if (max_off < epsilon<T>) break;
    T theta = (a(q, q) - a(p, p)) / (T{2} * a(p, q));
    T t = std::copysign(T{1} / (std::abs(theta) + std::sqrt(theta * theta + T{1})), theta);
    T c = T{1} / std::sqrt(t * t + T{1});
    T s_val = t * c;
    for (size_t i = 0; i < 3; ++i) {
      T aip = a(i, p);
      T aiq = a(i, q);
      a(i, p) = c * aip - s_val * aiq;
      a(i, q) = s_val * aip + c * aiq;
      T vip = eigvecs(i, p);
      T viq = eigvecs(i, q);
      eigvecs(i, p) = c * vip - s_val * viq;
      eigvecs(i, q) = s_val * vip + c * viq;
    }
    for (size_t i = 0; i < 3; ++i) {
      a(p, i) = a(i, p);
      a(q, i) = a(i, q);
    }
    a(p, q) = T{0};
    a(q, p) = T{0};
  }
  for (size_t i = 0; i < 3; ++i)
    eigvals[i] = a(i, i);
  return {eigvals, eigvecs};
}

} // namespace detail
} // namespace geom
