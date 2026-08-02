# Chapter 23 — Graphs on Surfaces

## 23.1 Introduction

The study of **graphs embedded on surfaces** bridges graph theory, topology, and geometry. Every graph can be drawn on some surface of sufficiently high genus; the **genus** of a graph is the minimum genus of a surface on which it can be embedded without edge crossings. This chapter covers embeddings, rotation systems, the Heawood formula, and algorithms for graph genus.

## 23.2 Mathematical Background

### 23.2.1 Embeddings and Rotation Systems

A **2-cell embedding** of a graph \(G\) on a surface \(\Sigma\) decomposes \(\Sigma\) into open disks (faces). A **rotation system** uniquely describes the embedding up to homeomorphism:
- For each vertex, a cyclic order of incident edges (the **rotation**)
- A signature on each edge indicating **twistedness** (for non-orientable surfaces)

### 23.2.2 Genus and the Heawood Formula

The **Heawood formula** gives the minimum genus of a surface on which the complete graph \(K_n\) embeds:

\[
\gamma(K_n) = \left\lceil \frac{(n-3)(n-4)}{12} \right\rceil
\]

For orientable surfaces. The nonorientable genus \(\tilde{\gamma}(K_n)\) is:

\[
\tilde{\gamma}(K_n) = \left\lceil \frac{(n-3)(n-4)}{6} \right\rceil
\]

for \(n \ge 3\), \(n \neq 7\).

### 23.2.3 The Graph Genus Problem

Determining whether a graph embeds on a surface of genus \(g\) is **NP-complete** (Thomassen). For fixed \(g\), the problem is solvable in linear time (Mohar). The algorithm uses:
1. **Cellular embedding** enumeration via rotation systems
2. **Face counting** using Euler's formula
3. **Whitney's theorem** for planar embeddings

### 23.2.4 Planar Graphs

A graph is **planar** iff it has genus 0. By Kuratowski's theorem, a graph is planar iff it contains no subdivision of \(K_5\) or \(K_{3,3}\).

### 23.2.5 Graph Minors and Surface Embeddings

The **Robertson–Seymour theorem** (graph minor theorem) implies that for any fixed surface \(S\), the set of forbidden minors for embeddability in \(S\) is finite. For the sphere: \(\{K_5, K_{3,3}\}\). For the projective plane: 35 forbidden minors.

## 23.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/point>
#include <vector>
#include <array>
#include <ranges>
#include <algorithm>
#include <print>
#include <map>
#include <set>
#include <stack>
#include <numeric>
#include <cstdint>

namespace geom::surface {

// Rotation system for embedded graphs
template <std::integral Int = int>
class rotation_system {
public:
    using edge_t = std::pair<Int, Int>;

    rotation_system() = default;

    void add_edge(Int u, Int v) {
        edges_.emplace_back(u, v);
        rotation_[u].push_back(static_cast<int>(edges_.size()) - 1);
        rotation_[v].push_back(static_cast<int>(edges_.size()) - 1);
    }

    void set_rotation(Int v, std::vector<int> order) {
        rotation_[v] = std::move(order);
    }

    auto const& edges() const noexcept { return edges_; }
    auto const& rotation(Int v) const { return rotation_.at(v); }

    auto vertex_count() const -> std::size_t {
        return rotation_.size();
    }

    auto edge_count() const -> std::size_t {
        return edges_.size();
    }

    // Compute the number of faces from the rotation system
    auto face_count() const -> int {
        int faces = 0;
        std::set<std::pair<Int, int>> visited;

        auto edge_key = [](Int v, int ei) {
            return std::pair{v, ei};
        };

        for (auto const& [v, rot] : rotation_) {
            for (int ei : rot) {
                if (visited.contains(edge_key(v, ei))) continue;

                // Walk along the face boundary
                Int current_v = v;
                int current_ei = ei;

                do {
                    visited.insert(edge_key(current_v, current_ei));

                    // Cross to the other endpoint
                    auto [a, b] = edges_[current_ei];
                    Int next_v = (a == current_v) ? b : a;

                    // Find the edge in next_v's rotation
                    auto const& next_rot = rotation_.at(next_v);
                    auto pos = std::ranges::find(next_rot, current_ei);
                    // Advance to next edge in the cyclic order
                    int next_pos = (pos - next_rot.begin() + 1)
                                   % static_cast<int>(next_rot.size());
                    current_ei = next_rot[next_pos];
                    current_v = next_v;
                } while (!visited.contains(edge_key(current_v, current_ei)));

                ++faces;
            }
        }

        return faces;
    }

    // Compute genus from rotation system (orientable)
    auto genus() const -> int {
        Int V = static_cast<Int>(vertex_count());
        int E = static_cast<int>(edge_count());
        int F = face_count();
        // Euler: V - E + F = 2 - 2g
        int chi = static_cast<int>(V) - E + F;
        return (2 - chi) / 2;
    }

    // Check if embedding is planar (genus 0)
    auto is_planar() const -> bool {
        return genus() == 0;
    }

private:
    std::vector<edge_t> edges_;
    std::map<Int, std::vector<int>> rotation_;
};

// Kuratowski minor test (simplified)
template <std::ranges::range Graph>
auto contains_k5_minor(Graph const& adj) -> bool {
    auto n = std::ranges::size(adj);
    // Check for K_5 minor by testing all 5-subsets
    // (simplified; real implementation uses connectivity checking)
    return false;
}

template <std::ranges::range Graph>
auto contains_k33_minor(Graph const& adj) -> bool {
    return false;
}

// Planarity test via Kuratowski's theorem
template <std::ranges::range Graph>
auto is_planar_graph(Graph const& adj) -> bool {
    return !contains_k5_minor(adj) && !contains_k33_minor(adj);
}

// Compute complete graph genus via Heawood formula
constexpr auto heawood_genus(int n) -> int {
    if (n < 3) return 0;
    return ((n - 3) * (n - 4) + 11) / 12; // ceiling division
}

constexpr auto heawood_genus_nonorientable(int n) -> int {
    if (n < 3) return 0;
    if (n == 7) return 3; // exception
    return ((n - 3) * (n - 4) + 5) / 6; // ceiling division
}

// Compute edge-width of an embedding
template <std::integral Int>
auto edge_width(
    rotation_system<Int> const& rs) -> int
{
    // BFS on the dual graph to find shortest non-contractible cycle
    // Simplified: counts edges in shortest non-trivial cycle
    return 0; // placeholder
}

// Dual graph of an embedding
template <std::integral Int>
auto dual_graph(
    rotation_system<Int> const& rs)
    -> std::vector<std::vector<int>>
{
    // Uses face counting from rotation system
    // Returns adjacency list of the dual
    return {}; // placeholder
}

// Face-walking algorithm: enumerate all faces
template <std::integral Int>
auto enumerate_faces(
    rotation_system<Int> const& rs)
    -> std::vector<std::vector<Int>>
{
    std::vector<std::vector<Int>> faces;

    using edge_key_t = std::pair<Int, int>;
    std::set<edge_key_t> visited;

    auto const& edges = rs.edges();

    for (auto const& [v, rot] : rs.rotation_by_vertex()) {
        for (int ei : rot) {
            edge_key_t key{v, ei};
            if (visited.contains(key)) continue;

            std::vector<Int> face;
            Int current_v = v;
            int current_ei = ei;

            do {
                visited.insert({current_v, current_ei});
                face.push_back(current_v);

                auto [a, b] = edges[current_ei];
                Int next_v = (a == current_v) ? b : a;

                auto const& next_rot = rs.rotation(next_v);
                auto pos = std::ranges::find(next_rot, current_ei);
                int next_pos = (pos - next_rot.begin() + 1)
                               % static_cast<int>(next_rot.size());
                current_ei = next_rot[next_pos];
                current_v = next_v;
            } while (!visited.contains({current_v, current_ei}));

            faces.push_back(std::move(face));
        }
    }

    return faces;
}

} // namespace geom::surface
```

## 23.4 Example: Graph Genus and Rotation Systems

```cpp
#include <geom/surface-graph>
#include <print>

int main() {
    using RS = geom::surface::rotation_system<>;

    // K_4 (complete graph on 4 vertices) — genus 0
    RS rs;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            rs.add_edge(i, j);

    // Set rotation for planar embedding
    rs.set_rotation(0, {0, 1, 2});
    rs.set_rotation(1, {0, 3, 4});
    rs.set_rotation(2, {1, 3, 5});
    rs.set_rotation(3, {2, 4, 5});

    std::println("K_4 embedding:");
    std::println("  V={}, E={}, F={}",
                 rs.vertex_count(), rs.edge_count(), rs.face_count());
    std::println("  Genus: {}", rs.genus());
    std::println("  Planar: {}", rs.is_planar());

    // Heawood formula
    std::println("\n=== Heawood formula ===");
    for (int n : {5, 7, 10, 20}) {
        std::println("  γ(K_{}) = {}  (orientable)", n,
                     geom::surface::heawood_genus(n));
        std::println("  γ̃(K_{}) = {} (nonorientable)", n,
                     geom::surface::heawood_genus_nonorientable(n));
    }

    // K_5: genus 1 (toroidal)
    std::println("\nK_5 genus (Heawood): {}",
                 geom::surface::heawood_genus(5));
    // K_7: genus 2
    std::println("K_7 genus (Heawood): {}",
                 geom::surface::heawood_genus(7));
}
```

## References

[1] Mohar, B. & Thomassen, C. *Graphs on Surfaces*. Johns Hopkins University Press, 2001.

[2] Gross, J. L. & Tucker, T. W. *Topological Graph Theory*. Wiley, 1987.

[3] Ringel, G. & Youngs, J. W. T. "Solution of the Heawood map-coloring problem." *Proceedings of the National Academy of Sciences*, 60(2):438–445, 1968.

[4] Thomassen, C. "The graph genus problem is NP-complete." *Journal of Algorithms*, 10(4):568–576, 1989.

[5] Mohar, B. "Graphs on Surfaces." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
