#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/bbox.h>
#include <geom/core/polygon.h>
#include <geom/core/segment.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <queue>
#include <random>
#include <ranges>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace geom {

template <scalar T>
class PRM {
public:
    using value_type = T;

    PRM() = default;

    void build(std::span<const Polygon<T>> obstacles, size_t num_samples, T connection_radius) {
        clear();
        obstacles_.assign(obstacles.begin(), obstacles.end());
        connection_radius_ = connection_radius;
        build_roadmap(num_samples);
    }

    std::vector<Point<T, 2>> plan(const Point<T, 2>& start, const Point<T, 2>& goal) {
        if (nodes_.empty()) return {};
        auto start_idx = add_node(start);
        auto goal_idx = add_node(goal);
        connect_node(start_idx);
        connect_node(goal_idx);
        auto path = dijkstra(start_idx, goal_idx);
        nodes_.pop_back();
        if (nodes_.size() > static_cast<size_t>(goal_idx)) {
            adjacency_.resize(goal_idx);
        } else {
            adjacency_.resize(nodes_.size());
        }
        if (!path.empty() && path.front() != start_idx) return {};
        if (!path.empty() && path.back() != goal_idx) return {};
        std::vector<Point<T, 2>> result;
        for (auto idx : path)
            result.push_back(nodes_[idx]);
        return result;
    }

    void clear() {
        nodes_.clear();
        adjacency_.clear();
        obstacles_.clear();
    }

private:
    std::vector<Point<T, 2>> nodes_;
    std::vector<std::vector<size_t>> adjacency_;
    std::vector<Polygon<T>> obstacles_;
    T connection_radius_{};

    bool collision_free(const Point<T, 2>& a, const Point<T, 2>& b) const {
        Segment<T, 2> seg(a, b);
        for (const auto& obs : obstacles_) {
            for (size_t i = 0; i < obs.size(); ++i) {
                if (seg.intersect(obs.edge(i))) return false;
            }
            if (obs.contains(a) || obs.contains(b)) return false;
        }
        return true;
    }

    bool collision_free_point(const Point<T, 2>& p) const {
        for (const auto& obs : obstacles_)
            if (obs.contains(p)) return false;
        return true;
    }

    size_t add_node(const Point<T, 2>& p) {
        nodes_.push_back(p);
        adjacency_.emplace_back();
        return nodes_.size() - 1;
    }

    void connect_node(size_t idx) {
        const auto& p = nodes_[idx];
        for (size_t j = 0; j < nodes_.size(); ++j) {
            if (j == idx) continue;
            T d = p.distance(nodes_[j]);
            if (d > connection_radius_) continue;
            if (collision_free(p, nodes_[j])) {
                adjacency_[idx].push_back(j);
                adjacency_[j].push_back(idx);
            }
        }
    }

    void build_roadmap(size_t num_samples) {
        BBox<T, 2> world;
        for (const auto& obs : obstacles_)
            world.extend(obs.bbox());
        auto ext = world.extent();
        std::mt19937 rng{std::random_device{}()};
        std::uniform_real_distribution<T> dist_x(world.min().x(), world.max().x());
        std::uniform_real_distribution<T> dist_y(world.min().y(), world.max().y());
        std::vector<size_t> sample_indices;
        while (sample_indices.size() < num_samples) {
            Point<T, 2> p{dist_x(rng), dist_y(rng)};
            if (!collision_free_point(p)) continue;
            size_t idx = add_node(p);
            sample_indices.push_back(idx);
        }
        for (auto idx : sample_indices)
            connect_node(idx);
    }

    std::vector<size_t> dijkstra(size_t start, size_t goal) const {
        if (start >= nodes_.size() || goal >= nodes_.size()) return {};
        using pair = std::pair<T, size_t>;
        std::priority_queue<pair, std::vector<pair>, std::greater<pair>> pq;
        std::vector<T> dist(nodes_.size(), std::numeric_limits<T>::max());
        std::vector<size_t> prev(nodes_.size(), static_cast<size_t>(-1));
        dist[start] = T{0};
        pq.emplace(T{0}, start);
        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d > dist[u]) continue;
            if (u == goal) break;
            for (auto v : adjacency_[u]) {
                T w = nodes_[u].distance(nodes_[v]);
                if (dist[u] + w < dist[v]) {
                    dist[v] = dist[u] + w;
                    prev[v] = u;
                    pq.emplace(dist[v], v);
                }
            }
        }
        if (prev[goal] == static_cast<size_t>(-1)) return {};
        std::vector<size_t> path;
        for (size_t at = goal; at != start; at = prev[at]) {
            path.push_back(at);
        }
        path.push_back(start);
        std::ranges::reverse(path);
        return path;
    }
};

template <scalar T>
class RRT {
public:
    using value_type = T;

    RRT(const BBox<T, 2>& bounds, std::span<const Polygon<T>> obstacles)
        : bounds_(bounds), obstacles_(obstacles.begin(), obstacles.end()) {}

    std::vector<Point<T, 2>> plan(const Point<T, 2>& start, const Point<T, 2>& goal, size_t max_iters, T step_size) {
        std::vector<Point<T, 2>> tree;
        std::vector<size_t> parent;
        tree.push_back(start);
        parent.push_back(static_cast<size_t>(-1));

        auto nearest = [&](const Point<T, 2>& p) -> size_t {
            size_t best = 0;
            T best_d = p.squared_distance(tree[0]);
            for (size_t i = 1; i < tree.size(); ++i) {
                T d = p.squared_distance(tree[i]);
                if (d < best_d) { best_d = d; best = i; }
            }
            return best;
        };

        auto steer = [&](const Point<T, 2>& from, const Point<T, 2>& to) -> Point<T, 2> {
            T d = from.distance(to);
            if (d <= step_size) return to;
            Vector<T, 2> dir(from, to);
            return from + dir * (step_size / d);
        };

        auto collision_free_edge = [&](const Point<T, 2>& a, const Point<T, 2>& b) -> bool {
            Segment<T, 2> seg(a, b);
            for (const auto& obs : obstacles_) {
                for (size_t i = 0; i < obs.size(); ++i)
                    if (seg.intersect(obs.edge(i))) return false;
                if (obs.contains(a) || obs.contains(b)) return false;
            }
            return true;
        };

        std::mt19937 rng{std::random_device{}()};
        for (size_t iter = 0; iter < max_iters; ++iter) {
            Point<T, 2> sample = [&]() -> Point<T, 2> {
                if (std::uniform_real_distribution<T>{0, 1}(rng) < T{0.05})
                    return goal;
                std::uniform_real_distribution<T> rx(bounds_.min().x(), bounds_.max().x());
                std::uniform_real_distribution<T> ry(bounds_.min().y(), bounds_.max().y());
                return Point<T, 2>{rx(rng), ry(rng)};
            }();

            size_t near_idx = nearest(sample);
            Point<T, 2> new_node = steer(tree[near_idx], sample);
            if (!collision_free_edge(tree[near_idx], new_node)) continue;

            tree.push_back(new_node);
            parent.push_back(near_idx);

            if (new_node.distance(goal) <= step_size) {
                if (collision_free_edge(new_node, goal)) {
                    tree.push_back(goal);
                    parent.push_back(tree.size() - 2);
                    std::vector<Point<T, 2>> path;
                    size_t at = tree.size() - 1;
                    while (at != static_cast<size_t>(-1)) {
                        path.push_back(tree[at]);
                        at = parent[at];
                    }
                    std::ranges::reverse(path);
                    return path;
                }
            }
        }
        return {};
    }

private:
    BBox<T, 2> bounds_;
    std::vector<Polygon<T>> obstacles_;
};

template <scalar T>
Polygon<T> configuration_space_obstacle(const Polygon<T>& robot, const Polygon<T>& obstacle) {
    std::vector<Point<T, 2>> minkowski_sum;
    for (size_t i = 0; i < robot.size(); ++i) {
        const auto& rv = robot[i];
        for (size_t j = 0; j < obstacle.size(); ++j) {
            const auto& ov = obstacle[j];
            minkowski_sum.push_back(rv - ov);
        }
    }
    auto cmp = [](const Point<T, 2>& a, const Point<T, 2>& b) {
        return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y());
    };
    auto cross_dir = [](const Point<T, 2>& o, const Point<T, 2>& a, const Point<T, 2>& b) -> T {
        return (a.x() - o.x()) * (b.y() - o.y()) - (a.y() - o.y()) * (b.x() - o.x());
    };
    std::ranges::sort(minkowski_sum, cmp);
    std::vector<Point<T, 2>> hull;
    hull.reserve(minkowski_sum.size());
    for (const auto& p : minkowski_sum) {
        while (hull.size() >= 2 && cross_dir(hull[hull.size() - 2], hull.back(), p) <= T{0})
            hull.pop_back();
        hull.push_back(p);
    }
    size_t lower_len = hull.size();
    for (auto it = minkowski_sum.rbegin() + 1; it != minkowski_sum.rend(); ++it) {
        while (hull.size() > lower_len && cross_dir(hull[hull.size() - 2], hull.back(), *it) <= T{0})
            hull.pop_back();
        hull.push_back(*it);
    }
    if (hull.size() > 1) hull.pop_back();
    return Polygon<T>{std::move(hull)};
}

namespace detail {

template <scalar T>
bool visible(const Point<T, 2>& a, const Point<T, 2>& b, std::span<const Polygon<T>> obstacles) {
    Segment<T, 2> seg(a, b);
    for (const auto& obs : obstacles) {
        if (obs.contains(a) || obs.contains(b)) return false;
        for (size_t i = 0; i < obs.size(); ++i) {
            if (seg.intersect(obs.edge(i))) return false;
        }
    }
    return true;
}

} // namespace detail

template <scalar T>
std::vector<Point<T, 2>> shortest_path_among_obstacles(
    const Point<T, 2>& start, const Point<T, 2>& goal, std::span<const Polygon<T>> obstacles) {
    std::vector<Point<T, 2>> vertices;
    vertices.push_back(start);
    vertices.push_back(goal);
    for (const auto& obs : obstacles)
        for (const auto& v : obs.vertices())
            vertices.push_back(v);

    size_t n = vertices.size();
    using pair = std::pair<T, size_t>;
    std::vector<std::vector<pair>> adj(n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (detail::visible(vertices[i], vertices[j], obstacles)) {
                T w = vertices[i].distance(vertices[j]);
                adj[i].emplace_back(w, j);
                adj[j].emplace_back(w, i);
            }
        }
    }

    std::priority_queue<pair, std::vector<pair>, std::greater<pair>> pq;
    std::vector<T> dist(n, std::numeric_limits<T>::max());
    std::vector<size_t> prev(n, static_cast<size_t>(-1));
    dist[0] = T{0};
    pq.emplace(T{0}, size_t{0});
    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u]) continue;
        if (u == 1) break;
        for (auto [w, v] : adj[u]) {
            if (dist[u] + w < dist[v]) {
                dist[v] = dist[u] + w;
                prev[v] = u;
                pq.emplace(dist[v], v);
            }
        }
    }
    if (prev[1] == static_cast<size_t>(-1)) return {};
    std::vector<Point<T, 2>> path;
    for (size_t at = 1; at != static_cast<size_t>(-1); at = prev[at])
        path.push_back(vertices[at]);
    std::ranges::reverse(path);
    return path;
}

} // namespace geom
