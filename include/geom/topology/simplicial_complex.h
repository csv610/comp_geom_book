#pragma once

#include <geom/core/concepts.h>

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <map>
#include <ranges>
#include <set>
#include <vector>

namespace geom {

class SimplicialComplex {
public:
  using simplex_t = std::vector<size_t>;

  SimplicialComplex() = default;

  void add_simplex(std::vector<size_t> vertices) {
    std::ranges::sort(vertices);
    auto [first, last] = std::ranges::unique(vertices);
    vertices.erase(first, last);
    if (vertices.empty()) return;
    add_simplex_recursive(vertices);
  }

  [[nodiscard]] int euler_characteristic() const {
    int chi = 0;
    for (size_t d = 0; d < simplices_by_dim_.size(); ++d) {
      if (d % 2 == 0)
        chi += static_cast<int>(simplices_by_dim_[d].size());
      else
        chi -= static_cast<int>(simplices_by_dim_[d].size());
    }
    return chi;
  }

  [[nodiscard]] size_t betti_number(size_t k) const {
    size_t num_k = (k < simplices_by_dim_.size()) ? simplices_by_dim_[k].size() : 0;
    size_t rank_dk = boundary_rank(k);
    size_t rank_dk1 = boundary_rank(k + 1);

    size_t nullity_k = (k == 0) ? num_k : num_k - rank_dk;
    if (rank_dk1 > nullity_k) return 0;
    return nullity_k - rank_dk1;
  }

  [[nodiscard]] SimplicialComplex skeleton(size_t k) const {
    SimplicialComplex result;
    for (size_t d = 0; d <= k && d < simplices_by_dim_.size(); ++d)
      for (const auto& [simplex, id] : simplices_by_dim_[d])
        result.add_simplex(simplex);
    return result;
  }

  [[nodiscard]] size_t num_simplices(size_t dim) const {
    if (dim >= simplices_by_dim_.size()) return 0;
    return simplices_by_dim_[dim].size();
  }

private:
  std::vector<std::map<simplex_t, size_t>> simplices_by_dim_;
  size_t next_id_ = 0;

  void add_simplex_recursive(const simplex_t& vertices) {
    size_t dim = vertices.size() - 1;
    if (dim >= simplices_by_dim_.size())
      simplices_by_dim_.resize(dim + 1);

    auto& smap = simplices_by_dim_[dim];
    if (smap.contains(vertices)) return;
    smap[vertices] = next_id_++;

    for (size_t skip = 0; skip < vertices.size(); ++skip) {
      simplex_t face;
      face.reserve(vertices.size() - 1);
      for (size_t i = 0; i < vertices.size(); ++i)
        if (i != skip) face.push_back(vertices[i]);
      add_simplex_recursive(face);
    }
  }

  [[nodiscard]] size_t boundary_rank(size_t k) const {
    if (k == 0) return 0;
    if (k >= simplices_by_dim_.size()) return 0;
    if (k - 1 >= simplices_by_dim_.size()) return 0;

    const auto& k_simplices = simplices_by_dim_[k];
    const auto& km1_simplices = simplices_by_dim_[k - 1];

    if (k_simplices.empty() || km1_simplices.empty()) return 0;

    size_t rows = km1_simplices.size();
    size_t cols = k_simplices.size();

    std::vector<std::vector<size_t>> columns(cols);

    size_t ci = 0;
    for (const auto& [simplex, id] : k_simplices) {
      for (size_t remove = 0; remove < simplex.size(); ++remove) {
        simplex_t face;
        for (size_t i = 0; i < simplex.size(); ++i)
          if (i != remove) face.push_back(simplex[i]);

        auto fit = km1_simplices.find(face);
        if (fit != km1_simplices.end())
          columns[ci].push_back(fit->second);
      }
      ++ci;
    }

    return gaussian_elimination_rank(columns);
  }

  [[nodiscard]] static size_t gaussian_elimination_rank(std::vector<std::vector<size_t>>& columns) {
    if (columns.empty()) return 0;

    size_t rank = 0;
    std::map<size_t, size_t> pivot_to_col;

    for (size_t c = 0; c < columns.size(); ++c) {
      auto& col = columns[c];
      if (col.empty()) continue;

      std::ranges::sort(col);

      size_t pivot = col.back();

      while (pivot_to_col.contains(pivot)) {
        size_t pc = pivot_to_col[pivot];
        std::vector<size_t> new_col;
        std::ranges::set_symmetric_difference(col, columns[pc], std::back_inserter(new_col));
        col = std::move(new_col);
        if (col.empty()) break;
        std::ranges::sort(col);
        pivot = col.back();
      }

      if (!col.empty()) {
        pivot_to_col[pivot] = c;
        ++rank;
      }
    }

    return rank;
  }
};

} // namespace geom
