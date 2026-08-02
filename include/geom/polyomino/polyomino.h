#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <ranges>
#include <set>
#include <utility>
#include <vector>

namespace geom {

class Polyomino {
    std::set<std::pair<int, int>> cells_;

public:
    Polyomino() = default;

    explicit Polyomino(std::set<std::pair<int, int>> cells) noexcept
        : cells_(std::move(cells)) {}

    void add_cell(int x, int y) {
        cells_.emplace(x, y);
    }

    [[nodiscard]] const std::set<std::pair<int, int>>& cells() const noexcept {
        return cells_;
    }

    [[nodiscard]] size_t area() const noexcept {
        return cells_.size();
    }

    [[nodiscard]] Polyomino rotate_90() const {
        std::set<std::pair<int, int>> r;
        for (const auto& [x, y] : cells_)
            r.emplace(-y, x);
        return Polyomino(std::move(r));
    }

    [[nodiscard]] Polyomino reflect() const {
        std::set<std::pair<int, int>> r;
        for (const auto& [x, y] : cells_)
            r.emplace(-x, y);
        return Polyomino(std::move(r));
    }

    [[nodiscard]] std::set<std::pair<int, int>> canonical_form() const {
        auto normalize = [](const std::set<std::pair<int, int>>& s) {
            if (s.empty()) return std::set<std::pair<int, int>>{};
            int mx = std::numeric_limits<int>::max();
            int my = std::numeric_limits<int>::max();
            for (const auto& [x, y] : s) {
                mx = std::min(mx, x);
                my = std::min(my, y);
            }
            std::set<std::pair<int, int>> out;
            for (const auto& [x, y] : s)
                out.emplace(x - mx, y - my);
            return out;
        };

        std::vector<std::set<std::pair<int, int>>> forms;
        forms.reserve(8);
        Polyomino r = rotate_90();
        Polyomino f = reflect();
        forms.push_back(normalize(cells_));
        forms.push_back(normalize(r.cells_));
        forms.push_back(normalize(r.rotate_90().cells_));
        forms.push_back(normalize(r.rotate_90().rotate_90().cells_));
        forms.push_back(normalize(f.cells_));
        forms.push_back(normalize(f.rotate_90().cells_));
        forms.push_back(normalize(f.rotate_90().rotate_90().cells_));
        forms.push_back(normalize(f.rotate_90().rotate_90().rotate_90().cells_));
        return *std::ranges::min_element(forms);
    }

    bool operator==(const Polyomino& other) const noexcept {
        return canonical_form() == other.canonical_form();
    }
};

namespace detail {

inline void redelmeier_recurse(
    std::set<std::pair<int, int>>& occupied,
    std::set<std::pair<int, int>>& untried,
    std::set<std::pair<int, int>>& used,
    size_t target,
    auto&& visitor) {
    if (occupied.size() == target) {
        visitor(occupied);
        return;
    }

    auto snapshot = untried;
    for (const auto& cell : snapshot) {
        if (!untried.contains(cell)) continue;

        occupied.insert(cell);
        untried.erase(cell);

        std::vector<std::pair<int, int>> fresh;
        constexpr std::pair<int, int> dirs[] = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
        for (const auto& [dx, dy] : dirs) {
            std::pair<int, int> nb{cell.first + dx, cell.second + dy};
            if (!occupied.contains(nb) && !untried.contains(nb) && !used.contains(nb)) {
                untried.insert(nb);
                fresh.push_back(nb);
            }
        }

        redelmeier_recurse(occupied, untried, used, target, visitor);

        occupied.erase(cell);
        for (const auto& nb : fresh)
            untried.erase(nb);
        used.insert(cell);
    }
}

} // namespace detail

inline std::vector<Polyomino> generate_polyominoes(size_t n) {
    if (n == 0) return {};

    std::vector<Polyomino> fixed;
    auto collector = [&](const std::set<std::pair<int, int>>& cells) {
        fixed.emplace_back(cells);
    };

    std::set<std::pair<int, int>> occupied{{0, 0}};
    std::set<std::pair<int, int>> untried{{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
    std::set<std::pair<int, int>> used;

    detail::redelmeier_recurse(occupied, untried, used, n, collector);

    std::set<std::set<std::pair<int, int>>> seen;
    std::vector<Polyomino> free;
    for (const auto& p : fixed) {
        auto canon = p.canonical_form();
        if (seen.insert(canon).second)
            free.emplace_back(canon);
    }
    return free;
}

inline size_t count_fixed_polyominoes(size_t n) {
    if (n == 0) return 0;

    size_t cnt = 0;
    auto counter = [&](const std::set<std::pair<int, int>>&) { ++cnt; };

    std::set<std::pair<int, int>> occupied{{0, 0}};
    std::set<std::pair<int, int>> untried{{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
    std::set<std::pair<int, int>> used;

    detail::redelmeier_recurse(occupied, untried, used, n, counter);
    return cnt;
}

} // namespace geom
