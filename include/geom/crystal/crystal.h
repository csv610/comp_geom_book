#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/bbox.h>
#include <geom/core/matrix.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <queue>
#include <ranges>
#include <set>
#include <span>
#include <stack>
#include <string>
#include <vector>

namespace geom {

template <scalar T>
class PeriodicFramework {
  std::vector<Point<T, 3>> motif_;
  std::vector<Vector<T, 3>> lattice_vectors_;

public:
  using value_type = T;

  PeriodicFramework() noexcept = default;

  PeriodicFramework(std::vector<Point<T, 3>> motif,
                    std::vector<Vector<T, 3>> lattice_vectors) noexcept
      : motif_(std::move(motif)), lattice_vectors_(std::move(lattice_vectors)) {}

  [[nodiscard]] const std::vector<Point<T, 3>>& motif() const noexcept { return motif_; }
  [[nodiscard]] const std::vector<Vector<T, 3>>& lattice_vectors() const noexcept { return lattice_vectors_; }

  [[nodiscard]] T unit_cell_volume() const noexcept {
    if (lattice_vectors_.size() < 3) return T{0};
    return triple_product(lattice_vectors_[0],
                          lattice_vectors_[1],
                          lattice_vectors_[2]);
  }

  [[nodiscard]] PeriodicFramework extend(size_t nx, size_t ny, size_t nz) const {
    std::vector<Point<T, 3>> new_motif;
    new_motif.reserve(motif_.size() * (nx + 1) * (ny + 1) * (nz + 1));
    for (size_t ix = 0; ix <= nx; ++ix)
      for (size_t iy = 0; iy <= ny; ++iy)
        for (size_t iz = 0; iz <= nz; ++iz) {
          Vector<T, 3> shift = lattice_vectors_[0] * T(ix)
                             + lattice_vectors_[1] * T(iy)
                             + lattice_vectors_[2] * T(iz);
          for (const auto& p : motif_)
            new_motif.push_back(p + shift);
        }
    return PeriodicFramework(std::move(new_motif), lattice_vectors_);
  }

  [[nodiscard]] std::vector<Point<T, 3>> all_atoms() const {
    return motif_;
  }

  [[nodiscard]] std::vector<Point<T, 3>> all_atoms_with_images(int nx, int ny, int nz) const {
    return extend(nx, ny, nz).all_atoms();
  }

  [[nodiscard]] bool is_auxetic(std::span<const T> strain_range) const {
    if (strain_range.size() < 2) return false;
    T v0 = unit_cell_volume();
    if (approx_zero(v0)) return false;
    int negative_count = 0;
    for (size_t i = 1; i < strain_range.size(); ++i) {
      T strain = strain_range[i];
      auto stretched = apply_strain(strain);
      T vol = stretched.unit_cell_volume();
      T poisson_ratio = -(stretched.lattice_vectors_[1].norm() -
                          lattice_vectors_[1].norm()) /
                        (lattice_vectors_[1].norm() * strain);
      if (poisson_ratio < T{0})
        ++negative_count;
    }
    return negative_count > 0;
  }

  [[nodiscard]] std::vector<BBox<T, 3>> void_analysis(const BBox<T, 3>& region) const {
    constexpr T grid_step = T{1};
    std::vector<BBox<T, 3>> voids;
    auto min_c = region.min();
    auto max_c = region.max();
    std::set<std::array<int, 3>> occupied;
    for (const auto& atom : motif_) {
      if (!region.contains(atom)) continue;
      int gi = int(std::floor((atom.x() - min_c.x()) / grid_step));
      int gj = int(std::floor((atom.y() - min_c.y()) / grid_step));
      int gk = int(std::floor((atom.z() - min_c.z()) / grid_step));
      for (int di = -1; di <= 1; ++di)
        for (int dj = -1; dj <= 1; ++dj)
          for (int dk = -1; dk <= 1; ++dk)
            occupied.insert({gi + di, gj + dj, gk + dk});
    }
    int gsx = int(std::ceil((max_c.x() - min_c.x()) / grid_step));
    int gsy = int(std::ceil((max_c.y() - min_c.y()) / grid_step));
    int gsz = int(std::ceil((max_c.z() - min_c.z()) / grid_step));
    std::set<std::array<int, 3>> visited;
    for (int gi = 0; gi < gsx; ++gi)
      for (int gj = 0; gj < gsy; ++gj)
        for (int gk = 0; gk < gsz; ++gk) {
          if (occupied.contains({gi, gj, gk})) continue;
          if (visited.contains({gi, gj, gk})) continue;
          std::stack<std::array<int, 3>> stack;
          stack.push({gi, gj, gk});
          visited.insert({gi, gj, gk});
          int min_xi = gi, max_xi = gi;
          int min_yi = gj, max_yi = gj;
          int min_zi = gk, max_zi = gk;
          while (!stack.empty()) {
            auto [ci, cj, ck] = stack.top(); stack.pop();
            min_xi = std::min(min_xi, ci); max_xi = std::max(max_xi, ci);
            min_yi = std::min(min_yi, cj); max_yi = std::max(max_yi, cj);
            min_zi = std::min(min_zi, ck); max_zi = std::max(max_zi, ck);
            for (int di = -1; di <= 1; ++di)
              for (int dj = -1; dj <= 1; ++dj)
                for (int dk = -1; dk <= 1; ++dk) {
                  if (std::abs(di) + std::abs(dj) + std::abs(dk) != 1) continue;
                  int ni = ci + di, nj = cj + dj, nk = ck + dk;
                  if (ni < 0 || ni >= gsx || nj < 0 || nj >= gsy || nk < 0 || nk >= gsz) continue;
                  if (occupied.contains({ni, nj, nk})) continue;
                  if (visited.contains({ni, nj, nk})) continue;
                  visited.insert({ni, nj, nk});
                  stack.push({ni, nj, nk});
                }
          }
          Point<T, 3> void_min(
            min_c.x() + min_xi * grid_step,
            min_c.y() + min_yi * grid_step,
            min_c.z() + min_zi * grid_step);
          Point<T, 3> void_max(
            min_c.x() + (max_xi + 1) * grid_step,
            min_c.y() + (max_yi + 1) * grid_step,
            min_c.z() + (max_zi + 1) * grid_step);
          voids.emplace_back(void_min, void_max);
        }
    return voids;
  }

private:
  [[nodiscard]] PeriodicFramework apply_strain(T epsilon) const {
    if (lattice_vectors_.size() < 3) return *this;
    auto new_lv = lattice_vectors_;
    new_lv[0] = new_lv[0] * (T{1} + epsilon);
    return PeriodicFramework(motif_, new_lv);
  }
};

template <scalar T>
[[nodiscard]] std::array<Vector<T, 3>, 3> unit_cell_vectors(
    const Point<T, 3>& a, const Point<T, 3>& b, const Point<T, 3>& c) noexcept {
  return {Vector<T, 3>(a), Vector<T, 3>(b), Vector<T, 3>(c)};
}

template <scalar T>
[[nodiscard]] std::string bravais_lattice_type(
    const std::array<Vector<T, 3>, 3>& lv) {
  T a_len = lv[0].norm();
  T b_len = lv[1].norm();
  T c_len = lv[2].norm();
  T alpha = std::acos(lv[1].dot(lv[2]) / (b_len * c_len));
  T beta  = std::acos(lv[0].dot(lv[2]) / (a_len * c_len));
  T gamma = std::acos(lv[0].dot(lv[1]) / (a_len * b_len));
  constexpr T eps = T(1e-6);
  bool a_eq_b = approx_equal(a_len, b_len, eps);
  bool b_eq_c = approx_equal(b_len, c_len, eps);
  bool a_eq_c = approx_equal(a_len, c_len, eps);
  bool alpha_90 = approx_equal(alpha, T(std::numbers::pi / 2), eps);
  bool beta_90  = approx_equal(beta,  T(std::numbers::pi / 2), eps);
  bool gamma_90 = approx_equal(gamma, T(std::numbers::pi / 2), eps);
  bool gamma_120 = approx_equal(gamma, T(2 * std::numbers::pi / 3), eps);

  if (a_eq_b && b_eq_c && alpha_90 && beta_90 && gamma_90)
    return "cubic";
  if (a_eq_b && alpha_90 && beta_90 && gamma_90)
    return "tetragonal";
  if (!a_eq_b && !b_eq_c && !a_eq_c && alpha_90 && beta_90 && gamma_90)
    return "orthorhombic";
  if (a_eq_b && b_eq_c && alpha_90 && beta_90 && gamma_120)
    return "rhombohedral";
  if (a_eq_b && beta_90 && gamma_90 && !alpha_90)
    return "hexagonal";
  if (alpha_90 && beta_90 && gamma_90)
    return "monoclinic";
  return "triclinic";
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> periodic_nbhd(
    const Point<T, 3>& query, T radius,
    const PeriodicFramework<T>& framework) {
  std::vector<Point<T, 3>> neighbors;
  const auto& motif = framework.motif();
  const auto& lv = framework.lattice_vectors();
  T r2 = radius * radius;
  if (lv.size() < 3) {
    for (const auto& atom : motif)
      if (query.squared_distance(atom) <= r2)
        neighbors.push_back(atom);
    return neighbors;
  }
  Matrix<T, 3, 3> lat_mat;
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      lat_mat(i, j) = lv[j][i];
  auto inv_lat = lat_mat.inverse();
  auto frac = inv_lat * query;
  int range = int(std::ceil(radius / std::min({lv[0].norm(), lv[1].norm(), lv[2].norm()}))) + 1;
  for (int ix = -range; ix <= range; ++ix)
    for (int iy = -range; iy <= range; ++iy)
      for (int iz = -range; iz <= range; ++iz) {
        Vector<T, 3> shift = lv[0] * T(ix) + lv[1] * T(iy) + lv[2] * T(iz);
        for (const auto& atom : motif) {
          Point<T, 3> shifted = atom + shift;
          if (query.squared_distance(shifted) <= r2)
            neighbors.push_back(shifted);
        }
      }
  return neighbors;
}

} // namespace geom
