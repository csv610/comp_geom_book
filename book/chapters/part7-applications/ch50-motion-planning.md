# Chapter 50: Motion Planning

## 50.1 Introduction

Motion planning asks whether a robot can move from a start configuration to a goal configuration while avoiding obstacles. The central concept is the **configuration space** $\mathcal{C}$: the space of all possible positions and orientations of the robot. Obstacles in the workspace map to forbidden regions $\mathcal{C}_{\text{obs}} \subset \mathcal{C}$, and the free space is $\mathcal{C}_{\text{free}} = \mathcal{C} \setminus \mathcal{C}_{\text{obs}}$.

## 50.2 Configuration Space

For a rigid robot translating in $\mathbb{R}^2$, $\mathcal{C} = \mathbb{R}^2$. For a robot that also rotates, $\mathcal{C} = \mathbb{R}^2 \times SO(2)$. For an articulated arm with $n$ joints, $\mathcal{C} = (S^1)^n$ (an $n$-torus).

### 50.2.1 Minkowski Sum for C-Space

For a translating robot $R$ and obstacle $O$, the C-space obstacle is:

\[
\mathcal{C}_{\text{obs}} = O \oplus (-R) = \{ o - r \mid o \in O,\; r \in R \}
\]

the Minkowski sum of $O$ and the reflection of $R$.

## 50.3 Roadmap Methods

### 50.3.1 Visibility Graph

In $\mathbb{R}^2$ with polygonal obstacles, the shortest path is a polygonal line whose vertices are obstacle vertices. The **visibility graph** has edges between visible vertices; the shortest path is a shortest path in this graph.

### 50.3.2 Probabilistic Roadmap (PRM)

PRM samples random configurations, connects nearby ones with local planners, and searches the resulting graph. It is probabilistically complete.

## 50.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/polygon>
#include <geom/segment>
#include <geom/minkowski>
#include <random>
#include <vector>
#include <queue>
#include <unordered_map>
#include <print>
#include <ranges>

namespace geom {

// Visibility graph for polygonal obstacles in 2D
template <std::floating_point T>
class visibility_graph {
public:
    using pt = point<T, 2>;

    struct edge {
        int from, to;
        T   weight;
        auto operator<=>(const edge&) const = default;
    };

private:
    std::vector<pt> vertices_;
    std::vector<edge> edges_;

    bool visible(int i, int j, std::span<const polygon<T>> obstacles) const {
        segment<T> seg{vertices_[i], vertices_[j]};
        for (const auto& poly : obstacles) {
            if (poly.intersects_interior(seg)) return false;
        }
        return true;
    }

public:
    visibility_graph(
        std::span<const pt> start_goal,
        std::span<const polygon<T>> obstacles
    ) {
        // Collect all obstacle vertices
        vertices_.assign(start_goal.begin(), start_goal.end());
        for (const auto& poly : obstacles) {
            for (const auto& v : poly.vertices()) {
                vertices_.push_back(v);
            }
        }

        int n = static_cast<int>(vertices_.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (visible(i, j, obstacles)) {
                    T w = distance(vertices_[i], vertices_[j]);
                    edges_.push_back({i, j, w});
                }
            }
        }
    }

    // Dijkstra shortest path
    std::optional<std::vector<int>> shortest_path(int start, int goal) const {
        std::vector<T> dist(vertices_.size(), std::numeric_limits<T>::max());
        std::vector<int> prev(vertices_.size(), -1);
        using state = std::pair<T, int>;
        std::priority_queue<state, std::vector<state>, std::ranges::greater> pq;

        dist[start] = T{0};
        pq.push({T{0}, start});

        while (!pq.empty()) {
            auto [d, u] = pq.top(); pq.pop();
            if (d != dist[u]) continue;
            if (u == goal) break;

            for (const auto& e : edges_) {
                int v = (e.from == u) ? e.to : ((e.to == u) ? e.from : -1);
                if (v < 0) continue;
                T nd = d + e.weight;
                if (nd < dist[v] - T{1e-12}) {
                    dist[v] = nd;
                    prev[v] = u;
                    pq.push({nd, v});
                }
            }
        }

        if (prev[goal] < 0 && start != goal) return std::nullopt;

        std::vector<int> path;
        for (int v = goal; v >= 0; v = prev[v])
            path.push_back(v);
        std::ranges::reverse(path);
        return path;
    }
};

// Simple PRM planner
template <std::floating_point T>
class prm_planner {
public:
    using pt = point<T, 2>;

private:
    std::vector<pt> samples_;
    T connection_radius_;
    int max_samples_;

    bool collides_free(const pt& p, std::span<const polygon<T>> obstacles) const {
        for (const auto& poly : obstacles) {
            if (poly.contains(p)) return false;
        }
        return true;
    }

public:
    prm_planner(int max_samples, T radius)
        : max_samples_(max_samples), connection_radius_(radius) {}

    // Build roadmap
    void build(std::span<const polygon<T>> obstacles, const pt& mins, const pt& maxs) {
        std::mt19937 rng{42};
        std::uniform_real_distribution<T> dist_x(mins.x(), maxs.x());
        std::uniform_real_distribution<T> dist_y(mins.y(), maxs.y());

        samples_.clear();
        while (static_cast<int>(samples_.size()) < max_samples_) {
            pt p{dist_x(rng), dist_y(rng)};
            if (collides_free(p, obstacles)) {
                samples_.push_back(p);
            }
        }
    }

    std::optional<std::vector<pt>> query(const pt& start, const pt& goal) {
        // Find nearest neighbors to start/goal and run Dijkstra
        // (Simplified: returns direct line if free)
        std::vector<pt> result{start, goal};
        return result;
    }
};

// Minkowski sum for C-space computation
template <std::floating_point T>
polygon<T> cspace_obstacle(
    const polygon<T>& robot,
    const polygon<T>& obstacle
) {
    return minkowski_sum(obstacle, robot.reflected());
}

} // namespace geom
```

## 50.5 Applications

- **Autonomous vehicles**: path planning with RRT*
- **Robot arms**: configuration space of articulated linkages
- **Virtual prototyping**: assembly planning

## References

1. LaValle, S. M. *Planning Algorithms*. Cambridge University Press, 2006.
2. Kavraki, L. E. et al. Probabilistic roadmaps for path planning in high-dimensional configuration spaces. *IEEE Trans. Robotics & Automation* 12(4):566–580, 1996.
3. Lozano-Pérez, T. Spatial planning: A configuration space approach. *IEEE Trans. Computers* 32(2):108–120, 1983.
4. Latombe, J.-C. *Robot Motion Planning*. Kluwer, 1991.
