#pragma once

#include <geom/core/concepts.h>

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <map>
#include <ranges>
#include <tuple>
#include <vector>

namespace geom {

class PersistentHomology {
public:
  using simplex_t = std::vector<size_t>;

  PersistentHomology() = default;

  void compute(std::span<const double> filtration_values,
               std::span<const simplex_t> simplices) {
    pairs_.clear();
    essential_.clear();
    dims_.clear();
    filtration_values_.assign(filtration_values.begin(), filtration_values.end());

    size_t n = simplices.size();
    if (n == 0) return;

    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), size_t{0});
    std::ranges::sort(order, [&](size_t i, size_t j) {
      if (filtration_values[i] != filtration_values[j])
        return filtration_values[i] < filtration_values[j];
      if (simplices[i].size() != simplices[j].size())
        return simplices[i].size() < simplices[j].size();
      return simplices[i] < simplices[j];
    });

    std::vector<simplex_t> sorted_simplices(n);
    std::vector<double> sorted_values(n);
    std::vector<size_t> orig_to_sorted(n);
    for (size_t si = 0; si < n; ++si) {
      size_t orig = order[si];
      sorted_simplices[si] = simplices[orig];
      std::ranges::sort(sorted_simplices[si]);
      sorted_values[si] = filtration_values[orig];
      orig_to_sorted[orig] = si;
      simplex_dim_.push_back(simplices[orig].size() - 1);
    }

    std::map<simplex_t, size_t> simplex_index;
    for (size_t i = 0; i < n; ++i)
      simplex_index[sorted_simplices[i]] = i;

    std::vector<std::vector<size_t>> boundary(n);
    for (size_t j = 0; j < n; ++j) {
      const auto& simp = sorted_simplices[j];
      if (simp.size() <= 1) continue;
      for (size_t remove = 0; remove < simp.size(); ++remove) {
        simplex_t face;
        face.reserve(simp.size() - 1);
        for (size_t i = 0; i < simp.size(); ++i)
          if (i != remove) face.push_back(simp[i]);

        auto it = simplex_index.find(face);
        if (it != simplex_index.end())
          boundary[j].push_back(it->second);
      }
    }

    std::map<size_t, size_t> pivot_to_col;
    std::vector<bool> is_paired_as_birth(n, false);

    for (size_t j = 0; j < n; ++j) {
      auto& col = boundary[j];
      while (true) {
        if (col.empty()) break;

        auto max_it = std::ranges::max_element(col);
        size_t lowest = *max_it;

        auto pit = pivot_to_col.find(lowest);
        if (pit == pivot_to_col.end()) {
          pivot_to_col[lowest] = j;
          is_paired_as_birth[lowest] = true;

          pairs_.emplace_back(sorted_values[lowest], sorted_values[j]);
          dims_.push_back(simplex_dim_[order[lowest]]);
          break;
        } else {
          std::vector<size_t> new_col;
          std::ranges::set_symmetric_difference(col, boundary[pit->second],
                                                 std::back_inserter(new_col));
          col = std::move(new_col);
        }
      }
    }

    for (size_t i = 0; i < n; ++i)
      if (!is_paired_as_birth[i])
        essential_.emplace_back(sorted_values[i], simplex_dim_[order[i]]);
  }

  [[nodiscard]] const std::vector<std::pair<double, double>>& persistence_pairs() const noexcept {
    return pairs_;
  }

  [[nodiscard]] const std::vector<size_t>& pair_dimensions() const noexcept {
    return dims_;
  }

  [[nodiscard]] std::vector<std::pair<double, size_t>> betti_curves(size_t dim) const {
    struct Event {
      double value;
      int delta;
      auto operator<=>(const Event&) const = default;
    };

    std::vector<Event> events;

    for (size_t pi = 0; pi < pairs_.size(); ++pi) {
      if (dims_[pi] != dim) continue;
      events.push_back({pairs_[pi].first, +1});
      events.push_back({pairs_[pi].second, -1});
    }

    for (const auto& [val, d] : essential_)
      if (d == dim)
        events.push_back({val, +1});

    std::ranges::sort(events, [](const Event& a, const Event& b) {
      return a.value < b.value;
    });

    std::vector<std::pair<double, size_t>> curve;
    size_t count = 0;
    double current_value = events.empty() ? 0.0 : events[0].value;

    for (const auto& e : events) {
      if (e.value > current_value) {
        curve.emplace_back(current_value, count);
        current_value = e.value;
      }
      count = static_cast<size_t>(static_cast<int>(count) + e.delta);
    }
    curve.emplace_back(current_value, count);

    return curve;
  }

private:
  std::vector<double> filtration_values_;
  std::vector<size_t> simplex_dim_;
  std::vector<std::pair<double, double>> pairs_;
  std::vector<size_t> dims_;
  std::vector<std::pair<double, size_t>> essential_;
};

} // namespace geom
