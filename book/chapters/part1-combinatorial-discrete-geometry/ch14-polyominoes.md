# Chapter 14: Polyominoes

## 14.1 Introduction

A **polyomino** is a plane geometric figure formed by joining unit squares edge-to-edge. Polyominoes are the 2D analog of polycubes in higher dimensions. The study of polyominoes encompasses enumeration, tiling, combinatorial design, and computational complexity.

## 14.2 Basic Definitions

A **polyomino** of size $n$ is an edge-connected set of $n$ unit squares in the square lattice $\mathbb{Z}^2$. Two polyominoes are considered equivalent if they are congruent under the dihedral group $D_4$ (rotations and reflections).

### 14.2.1 Classification

- **Free polyominoes**: considered up to rotation and reflection
- **One-sided polyominoes**: considered up to rotation only
- **Fixed polyominoes**: distinct positions count as different

## 14.3 Enumeration

The number of free polyominoes for $n = 1, \dots, 12$:
| $n$ | Free polyominoes |
|-----|------------------|
| 1 | 1 |
| 2 | 1 |
| 3 | 2 |
| 4 | 5 |
| 5 | 12 |
| 6 | 35 |
| 7 | 108 |
| 8 | 369 |
| 9 | 1285 |
| 10 | 4655 |
| 11 | 17073 |
| 12 | 63600 |

No closed-form enumeration formula is known.

## 14.4 Tiling with Polyominoes

Which polyominoes **tile the plane**? Golomb's sufficient conditions:
- A polyomino with a $2 \times 2$ block that can be repeated
- The "lattice tiling" condition: translations generate a tiling

### 14.4.1 Undecidability

Tiling a finite region with polyominoes is **NP-complete**; tiling the infinite plane is undecidable in general.

## 14.5 C++23 Implementation

```cpp
#include <geom/config>
#include <concepts>
#include <vector>
#include <set>
#include <map>
#include <ranges>
#include <algorithm>
#include <print>
#include <functional>
#include <generator>
#include <bitset>

namespace geom {

// A cell in the square lattice
struct cell {
    int x, y;
    auto operator<=>(const cell&) const = default;
};

// Polyomino: a set of cells with edge-connectivity
class polyomino {
    std::vector<cell> cells_;

public:
    polyomino() = default;
    explicit polyomino(std::vector<cell> c) : cells_(std::move(c)) {
        normalize();
    }

    // Translate so minimum cell is at (0,0)
    void normalize() {
        int min_x = std::ranges::min(cells_ | std::views::transform(&cell::x));
        int min_y = std::ranges::min(cells_ | std::views::transform(&cell::y));
        for (auto& c : cells_) { c.x -= min_x; c.y -= min_y; }
        std::ranges::sort(cells_);
    }

    bool contains(int x, int y) const {
        return std::ranges::contains(cells_, cell{x, y});
    }

    // Check edge-connectivity via BFS
    bool is_connected() const {
        if (cells_.empty()) return false;
        std::set<cell> visited;
        std::vector<cell> stack = {cells_[0]};
        visited.insert(cells_[0]);
        while (!stack.empty()) {
            auto c = stack.back(); stack.pop_back();
            for (auto [dx, dy] : std::vector<std::pair<int,int>>{
                     {1,0},{-1,0},{0,1},{0,-1}}) {
                cell n{c.x + dx, c.y + dy};
                if (contains(n.x, n.y) && !visited.contains(n)) {
                    visited.insert(n);
                    stack.push_back(n);
                }
            }
        }
        return visited.size() == cells_.size();
    }

    // Generate all transformations under D4
    std::vector<polyomino> all_transformations() const {
        std::set<std::vector<cell>> unique;
        auto transform = [&](int a, int b, int c, int d) {
            polyomino t;
            for (auto& cell : cells_)
                t.cells_.push_back(
                    {a * cell.x + b * cell.y,
                     c * cell.x + d * cell.y});
            t.normalize();
            unique.insert(t.cells_);
        };
        // D4 group: 4 rotations × 2 reflections
        transform( 1, 0,  0, 1); // identity
        transform( 0, 1, -1, 0); // 90°
        transform(-1, 0,  0,-1); // 180°
        transform( 0,-1,  1, 0); // 270°
        transform( 1, 0,  0,-1); // reflect x
        transform( 0,-1, -1, 0); // reflect diag
        transform(-1, 0,  0, 1); // reflect y
        transform( 0, 1,  1, 0); // reflect anti-diag

        std::vector<polyomino> result;
        for (auto& v : unique)
            result.emplace_back(v);
        return result;
    }

    // Canonical form: lexicographically smallest transformation
    polyomino canonical() const {
        auto xforms = all_transformations();
        return *std::ranges::min_element(xforms);
    }

    // Enumerate all free polyominoes of size n (Redelmeier's algorithm)
    static std::generator<polyomino> enumerate(int n) {
        std::set<cell> used;
        std::set<cell> candidates;

        // Start with a single cell
        candidates.insert({0, 0});

        // Recursive backtracking with cell / candidate set management
        // (simplified — full Redelmeier uses transfer-matrix method)
        std::function<void(int, std::set<cell>&, std::set<cell>&)> dfs;
        dfs = [&](int depth, auto& used, auto& cand) {
            if (depth == n) {
                polyomino p;
                for (auto& c : used) p.cells_.push_back(c);
                co_yield p;
                return;
            }
            // For each candidate, add it and generate new candidates
            while (!cand.empty()) {
                auto c = *cand.begin();
                cand.erase(cand.begin());

                used.insert(c);
                std::set<cell> new_candidates;
                for (auto [dx, dy] : std::vector<std::pair<int,int>>{
                         {1,0},{-1,0},{0,1},{0,-1}}) {
                    cell n{c.x + dx, c.y + dy};
                    if (!used.contains(n) && !cand.contains(n))
                        new_candidates.insert(n);
                }
                // To avoid duplicates, restrict generation order
                // (omitted for brevity)
                dfs(depth + 1, used, cand);
                used.erase(c);
            }
        };

        dfs(1, used, candidates);
    }

    const auto& cells() const { return cells_; }
};

// Check if a polyomino can tile a given rectangle
template <std::floating_point T>
bool can_tile_rectangle(const polyomino& p, int w, int h) {
    int area = static_cast<int>(p.cells().size());
    if ((w * h) % area != 0) return false;

    // Simple exact cover via backtracking
    // (NP-complete in general)
    std::vector<std::vector<bool>> board(h, std::vector<bool>(w, false));
    std::function<bool()> solve = [&]() -> bool {
        // Find first empty cell
        for (int y = 0; y < h; ++y)
            for (int x = 0; x < w; ++x)
                if (!board[y][x]) {
                    // Try placing each transformation at (x, y)
                    for (auto& t : p.all_transformations()) {
                        bool can_place = true;
                        for (auto& c : t.cells()) {
                            int px = x + c.x, py = y + c.y;
                            if (px >= w || py >= h || board[py][px]) {
                                can_place = false;
                                break;
                            }
                        }
                        if (can_place) {
                            for (auto& c : t.cells())
                                board[y + c.y][x + c.x] = true;
                            if (solve()) return true;
                            for (auto& c : t.cells())
                                board[y + c.y][x + c.x] = false;
                        }
                    }
                    return false;
                }
        return true; // full board covered
    };
    return solve();
}

} // namespace geom
```

## 14.6 Applications

- **Recreational mathematics** — Pentomino puzzles and packing problems
- **Crystallography** — surface adsorption patterns
- **VLSI design** — cell placement and floorplanning
- **Cellular automata** — pattern classification by polyomino shape

## References

1. Golomb, S. W. *Polyominoes: Puzzles, Patterns, Problems, and Packings*. 2nd ed., Princeton University Press, 1994.
2. Redelmeier, D. H. "Counting polyominoes." *Discrete Math.* 36.2 (1981): 191–203.
3. Conway, J. H., Lagarias, J. C. "Tiling with polyominoes and combinatorial group theory." *J. Combin. Theory Ser. A* 53.2 (1990): 183–208.
4. Demaine, E. D., Demaine, M. L. "Jigsaw puzzles, edge matching, and polyomino packing." *Discrete Comput. Geom.* (2007).
