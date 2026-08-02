#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>
#include <geom/core/bbox.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <ranges>
#include <set>
#include <span>
#include <string>
#include <vector>

namespace geom {

constexpr size_t Dynamic = size_t(-1);

template <scalar T>
class DynamicMatrix {
  size_t rows_{0}, cols_{0};
  std::vector<T> data_;

public:
  using value_type = T;

  DynamicMatrix() noexcept = default;

  DynamicMatrix(size_t rows, size_t cols, T init = T{})
      : rows_(rows), cols_(cols), data_(rows * cols, init) {}

  [[nodiscard]] size_t rows() const noexcept { return rows_; }
  [[nodiscard]] size_t cols() const noexcept { return cols_; }

  [[nodiscard]] T& operator()(size_t r, size_t c) noexcept {
    return data_[r * cols_ + c];
  }
  [[nodiscard]] const T& operator()(size_t r, size_t c) const noexcept {
    return data_[r * cols_ + c];
  }

  auto begin() noexcept { return data_.begin(); }
  auto begin() const noexcept { return data_.begin(); }
  auto end() noexcept { return data_.end(); }
  auto end() const noexcept { return data_.end(); }

  [[nodiscard]] DynamicMatrix transpose() const noexcept {
    DynamicMatrix result(cols_, rows_);
    for (size_t i = 0; i < rows_; ++i)
      for (size_t j = 0; j < cols_; ++j)
        result(j, i) = (*this)(i, j);
    return result;
  }
};

class DeBruijnGraph {
  size_t kmer_size_;
  std::map<std::string, std::set<std::string>> adj_;

public:
  DeBruijnGraph(const std::vector<std::string>& reads, size_t kmer_size)
      : kmer_size_(kmer_size) {
    for (const auto& read : reads) {
      if (read.size() < kmer_size + 1) continue;
      for (size_t i = 0; i + kmer_size <= read.size(); ++i) {
        std::string kmer = read.substr(i, kmer_size);
        std::string left = kmer.substr(0, kmer_size - 1);
        std::string right = kmer.substr(1, kmer_size - 1);
        adj_[left].insert(right);
      }
    }
  }

  [[nodiscard]] std::vector<std::string> contigs() const {
    std::map<std::string, int> in_degree;
    for (const auto& [node, neighbors] : adj_) {
      if (!in_degree.contains(node)) in_degree[node] = 0;
      for (const auto& nb : neighbors) {
        ++in_degree[nb];
        if (!adj_.contains(nb)) adj_[nb] = {};
      }
    }
    std::set<std::string> used;
    std::vector<std::string> result;
    for (const auto& [node, _] : adj_) {
      if (used.contains(node)) continue;
      bool is_start = (in_degree[node] != 1);
      if (!is_start) continue;
      std::string contig = node;
      std::string cur = node;
      while (true) {
        used.insert(cur);
        const auto& neighbors = adj_.at(cur);
        if (neighbors.size() != 1) break;
        std::string next = *neighbors.begin();
        if (used.contains(next) || in_degree[next] > 1) {
          if (!used.contains(next)) contig += next.back();
          break;
        }
        contig += next.back();
        cur = next;
      }
      if (contig.size() >= kmer_size_)
        result.push_back(contig);
    }
    return result;
  }

  [[nodiscard]] const auto& adjacency() const noexcept { return adj_; }
  [[nodiscard]] size_t kmer_size() const noexcept { return kmer_size_; }
};

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>> neighbor_joining(
    const DynamicMatrix<T>& dist, const std::vector<std::string>& labels) {
  size_t n = dist.rows();
  DynamicMatrix<T> d = dist;
  std::vector<size_t> active(n);
  std::iota(active.begin(), active.end(), 0);
  std::vector<std::pair<size_t, size_t>> tree;

  while (active.size() > 2) {
    size_t m = active.size();
    std::vector<T> total_dist(m, T{0});
    for (size_t i = 0; i < m; ++i)
      for (size_t j = 0; j < m; ++j)
        total_dist[i] += d(i, j);

    std::optional<size_t> best_i, best_j;
    T best_q = std::numeric_limits<T>::max();
    for (size_t i = 0; i < m; ++i)
      for (size_t j = i + 1; j < m; ++j) {
        T q = T(m - 2) * d(i, j) - total_dist[i] - total_dist[j];
        if (q < best_q) {
          best_q = q;
          best_i = i;
          best_j = j;
        }
      }

    if (!best_i) break;
    size_t i = *best_i, j = *best_j;
    tree.emplace_back(active[i], active[j]);

    T dij = d(i, j);
    T diu = (dij + (total_dist[i] - total_dist[j]) / T(m - 2)) / T{2};
    T dju = dij - diu;

    DynamicMatrix<T> new_d(m - 1, m - 1);
    size_t ni = 0;
    for (size_t a = 0; a < m; ++a) {
      if (a == i || a == j) continue;
      size_t nj = 0;
      for (size_t b = 0; b < m; ++b) {
        if (b == i || b == j) continue;
        new_d(ni, nj) = d(a, b);
        ++nj;
      }
      new_d(ni, m - 2) = (d(a, i) + d(a, j) - dij) / T{2};
      new_d(m - 2, ni) = new_d(ni, m - 2);
      ++ni;
    }

    std::vector<size_t> new_active;
    for (size_t a = 0; a < m; ++a)
      if (a != i && a != j) new_active.push_back(active[a]);
    new_active.push_back(active.size());
    active = std::move(new_active);
    d = std::move(new_d);
  }

  if (active.size() == 2)
    tree.emplace_back(active[0], active[1]);

  return tree;
}

template <scalar T>
[[nodiscard]] std::vector<Point<T, 3>> hi_c_reconstruction(
    const DynamicMatrix<T>& contact_matrix, size_t n_regions) {
  size_t n = contact_matrix.rows();
  if (n == 0) return {};

  DynamicMatrix<T> d(n, n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      if (i == j) { d(i, j) = T{0}; continue; }
      T c = std::max(contact_matrix(i, j), T{1});
      d(i, j) = T{1} / c;
    }

  DynamicMatrix<T> J(n, n, T{-1} / T(n));
  for (size_t i = 0; i < n; ++i) J(i, i) = T{1} - T{1} / T(n);
  DynamicMatrix<T> D2(n, n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      D2(i, j) = d(i, j) * d(i, j);
  DynamicMatrix<T> B = J * D2 * J;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j)
      B(i, j) = T{-0.5} * B(i, j);

  size_t dim = std::min(n_regions, size_t(3));
  std::vector<Point<T, 3>> coords(n);
  if (dim == 0) return coords;

  std::vector<T> eigvals(n);
  DynamicMatrix<T> eigvecs(n, n);
  power_iteration(B, 3, eigvals, eigvecs);

  for (size_t i = 0; i < n; ++i) {
    std::array<T, 3> pos{T{0}, T{0}, T{0}};
    for (size_t k = 0; k < dim; ++k) {
      T v = std::sqrt(std::max(eigvals[k], T{0}));
      pos[k] = eigvecs(i, k) * v;
    }
    coords[i] = Point<T, 3>(pos[0], pos[1], pos[2]);
  }
  return coords;
}

template <scalar T>
[[nodiscard]] std::vector<std::pair<size_t, size_t>> chromosomal_contact_map(
    const std::vector<Point<T, 3>>& loci_positions, T interaction_distance) {
  std::vector<std::pair<size_t, size_t>> contacts;
  T d2 = interaction_distance * interaction_distance;
  for (size_t i = 0; i < loci_positions.size(); ++i)
    for (size_t j = i + 1; j < loci_positions.size(); ++j)
      if (loci_positions[i].squared_distance(loci_positions[j]) <= d2)
        contacts.emplace_back(i, j);
  return contacts;
}

namespace detail {

template <scalar T>
void power_iteration(const DynamicMatrix<T>& mat, size_t k,
                     std::vector<T>& eigvals,
                     DynamicMatrix<T>& eigvecs) {
  size_t n = mat.rows();
  DynamicMatrix<T> residual = mat;
  for (size_t ki = 0; ki < std::min(k, n); ++ki) {
    std::vector<T> vec(n, T{1});
    for (int iter = 0; iter < 100; ++iter) {
      std::vector<T> next(n, T{0});
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
          next[i] += residual(i, j) * vec[j];
      T norm = std::sqrt(std::inner_product(next.begin(), next.end(),
                                            next.begin(), T{0}));
      if (norm < epsilon<T>) break;
      for (auto& v : next) v /= norm;
      T diff = T{0};
      for (size_t i = 0; i < n; ++i)
        diff += (next[i] - vec[i]) * (next[i] - vec[i]);
      vec = std::move(next);
      if (std::sqrt(diff) < epsilon<T>) break;
    }
    T eval = T{0};
    for (size_t i = 0; i < n; ++i) {
      T row_sum = T{0};
      for (size_t j = 0; j < n; ++j)
        row_sum += residual(i, j) * vec[j];
      eval += vec[i] * row_sum;
    }
    eigvals[ki] = eval;
    for (size_t i = 0; i < n; ++i)
      eigvecs(i, ki) = vec[i];
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j)
        residual(i, j) -= eval * vec[i] * vec[j];
  }
}

template <scalar T>
DynamicMatrix<T> operator*(const DynamicMatrix<T>& a,
                           const DynamicMatrix<T>& b) {
  size_t n = a.rows(), m = a.cols(), p = b.cols();
  DynamicMatrix<T> c(n, p);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < p; ++j)
      for (size_t k = 0; k < m; ++k)
        c(i, j) += a(i, k) * b(k, j);
  return c;
}

} // namespace detail
} // namespace geom
