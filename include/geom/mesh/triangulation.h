#pragma once

#include <geom/core/point.h>
#include <geom/core/polygon.h>
#include <geom/core/bbox.h>
#include <geom/core/concepts.h>

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <list>
#include <map>
#include <ranges>
#include <set>
#include <span>
#include <vector>

namespace geom {

template <scalar T>
class Triangulation {
public:
  struct Triangle {
    std::array<size_t, 3> vertices;

    [[nodiscard]] constexpr auto operator<=>(const Triangle&) const = default;
  };

  struct Edge {
    size_t a, b;

    [[nodiscard]] constexpr auto operator<=>(const Edge&) const = default;
  };

  Triangulation() = default;

  void triangulate(std::span<const Point<T, 2>> points) {
    vertices_.clear();
    triangles_.clear();
    vertices_.assign(points.begin(), points.end());

    size_t n = vertices_.size();
    if (n < 3) return;

    BBox<T, 2> bbox(vertices_);
    auto ext = bbox.extent();
    T max_dim = std::max(ext.x(), ext.y());
    if (max_dim <= T{0}) max_dim = T{1};
    auto center = bbox.center();

    T huge = T{20} * max_dim;
    size_t si = vertices_.size();
    vertices_.push_back(Point<T, 2>(center.x() - huge * T{2}, center.y() - huge));
    vertices_.push_back(Point<T, 2>(center.x() + huge * T{2}, center.y() - huge));
    vertices_.push_back(Point<T, 2>(center.x(), center.y() + huge * T{4}));

    triangles_.push_back(Triangle{si, si + 1, si + 2});

    for (size_t pi = 0; pi < n; ++pi) {
      std::vector<size_t> bad;
      for (size_t ti = 0; ti < triangles_.size(); ++ti)
        if (in_circumcircle(pi, triangles_[ti]))
          bad.push_back(ti);

      std::map<std::pair<size_t, size_t>, int> edge_count;
      for (size_t ti : bad) {
        const auto& tri = triangles_[ti];
        for (size_t e = 0; e < 3; ++e) {
          auto [a, b] = std::minmax(tri.vertices[e], tri.vertices[(e + 1) % 3]);
          ++edge_count[{a, b}];
        }
      }

      std::vector<Triangle> keep;
      keep.reserve(triangles_.size());
      for (size_t ti = 0; ti < triangles_.size(); ++ti)
        if (std::ranges::find(bad, ti) == bad.end())
          keep.push_back(triangles_[ti]);

      for (const auto& [edge, count] : edge_count)
        if (count == 1)
          keep.push_back({edge.first, edge.second, pi});

      triangles_ = std::move(keep);
    }

    std::erase_if(triangles_, [n](const Triangle& tri) {
      return tri.vertices[0] >= n || tri.vertices[1] >= n || tri.vertices[2] >= n;
    });
    vertices_.resize(n);

    for (auto& tri : triangles_)
      if (orientation(vertices_[tri.vertices[0]], vertices_[tri.vertices[1]], vertices_[tri.vertices[2]]) < T{0})
        std::swap(tri.vertices[1], tri.vertices[2]);

    rebuild_edges();
  }

  void triangulate_polygon(const Polygon<T>& poly) {
    vertices_.clear();
    triangles_.clear();

    auto verts = poly.vertices();
    if (verts.size() < 3) return;

    if (poly.signed_area() >= T{0})
      vertices_.assign(verts.begin(), verts.end());
    else
      vertices_.assign(verts.rbegin(), verts.rend());

    std::list<size_t> indices;
    for (size_t i = 0; i < vertices_.size(); ++i)
      indices.push_back(i);

    auto is_ear = [&](std::list<size_t>::iterator it) -> bool {
      auto prev = it == indices.begin() ? std::prev(indices.end()) : std::prev(it);
      auto next = std::next(it);
      if (next == indices.end()) next = indices.begin();

      size_t a = *prev, b = *it, c = *next;
      if (orientation(vertices_[a], vertices_[b], vertices_[c]) <= T{0})
        return false;

      for (auto vit = indices.begin(); vit != indices.end(); ++vit) {
        if (vit == prev || vit == it || vit == next) continue;
        if (point_in_triangle(vertices_[*vit], vertices_[a], vertices_[b], vertices_[c]))
          return false;
      }
      return true;
    };

    while (indices.size() > 3) {
      bool found = false;
      for (auto it = indices.begin(); it != indices.end(); ++it) {
        if (!is_ear(it)) continue;
        auto prev = it == indices.begin() ? std::prev(indices.end()) : std::prev(it);
        auto next = std::next(it);
        if (next == indices.end()) next = indices.begin();
        triangles_.push_back({*prev, *it, *next});
        indices.erase(it);
        found = true;
        break;
      }
      if (!found) break;
    }

    if (indices.size() == 3) {
      auto it = indices.begin();
      triangles_.push_back({*it, *std::next(it), *std::next(it, 2)});
    }

    for (auto& tri : triangles_)
      if (orientation(vertices_[tri.vertices[0]], vertices_[tri.vertices[1]], vertices_[tri.vertices[2]]) < T{0})
        std::swap(tri.vertices[1], tri.vertices[2]);

    rebuild_edges();
  }

  void refine(T max_area) {
    if (max_area <= T{0}) return;
    while (true) {
      size_t worst = triangles_.size();
      T worst_area = T{0};
      for (size_t i = 0; i < triangles_.size(); ++i) {
        T a = triangle_area(triangles_[i]);
        if (a > max_area && a > worst_area) {
          worst = i;
          worst_area = a;
        }
      }
      if (worst == triangles_.size()) break;

      const auto& tri = triangles_[worst];
      size_t a, b, c;
      find_longest_edge(tri, a, b, c);

      Point<T, 2> mid = (vertices_[a] + vertices_[b]) / T{2};
      size_t mi = vertices_.size();
      vertices_.push_back(mid);

      std::vector<Triangle> new_tris;
      new_tris.reserve(triangles_.size() + 1);
      for (const auto& t : triangles_) {
        bool has_a = false, has_b = false;
        size_t other = 0;
        for (size_t j = 0; j < 3; ++j) {
          if (t.vertices[j] == a) has_a = true;
          else if (t.vertices[j] == b) has_b = true;
          else other = t.vertices[j];
        }
        if (has_a && has_b) {
          new_tris.push_back({a, mi, other});
          new_tris.push_back({mi, b, other});
        } else {
          new_tris.push_back(t);
        }
      }
      triangles_ = std::move(new_tris);
    }
    rebuild_edges();
  }

  [[nodiscard]] const std::vector<Point<T, 2>>& vertices() const noexcept { return vertices_; }
  [[nodiscard]] const std::vector<Triangle>& triangles() const noexcept { return triangles_; }
  [[nodiscard]] const std::vector<Edge>& edges() const noexcept { return edges_; }

private:
  std::vector<Point<T, 2>> vertices_;
  std::vector<Triangle> triangles_;
  std::vector<Edge> edges_;

  [[nodiscard]] bool in_circumcircle(size_t pi, const Triangle& tri) const {
    const auto& p = vertices_[pi];
    const auto& a = vertices_[tri.vertices[0]];
    const auto& b = vertices_[tri.vertices[1]];
    const auto& c = vertices_[tri.vertices[2]];

    T ax = a.x() - p.x(), ay = a.y() - p.y();
    T bx = b.x() - p.x(), by = b.y() - p.y();
    T cx = c.x() - p.x(), cy = c.y() - p.y();

    T det = (ax * ax + ay * ay) * (bx * cy - cx * by)
          - (bx * bx + by * by) * (ax * cy - cx * ay)
          + (cx * cx + cy * cy) * (ax * by - bx * ay);

    T orient = orientation(a, b, c);
    return orient > T{0} ? det >= T{0} : det <= T{0};
  }

  [[nodiscard]] static bool point_in_triangle(const Point<T, 2>& p,
                                               const Point<T, 2>& a,
                                               const Point<T, 2>& b,
                                               const Point<T, 2>& c) {
    auto o1 = orientation(a, b, p);
    auto o2 = orientation(b, c, p);
    auto o3 = orientation(c, a, p);
    return (o1 >= T{0} && o2 >= T{0} && o3 >= T{0}) ||
           (o1 <= T{0} && o2 <= T{0} && o3 <= T{0});
  }

  [[nodiscard]] T triangle_area(const Triangle& tri) const {
    const auto& a = vertices_[tri.vertices[0]];
    const auto& b = vertices_[tri.vertices[1]];
    const auto& c = vertices_[tri.vertices[2]];
    return std::abs(cross(b - a, c - a)) / T{2};
  }

  void find_longest_edge(const Triangle& tri, size_t& a, size_t& b, size_t& c) const {
    T d01 = vertices_[tri.vertices[0]].squared_distance(vertices_[tri.vertices[1]]);
    T d12 = vertices_[tri.vertices[1]].squared_distance(vertices_[tri.vertices[2]]);
    T d20 = vertices_[tri.vertices[2]].squared_distance(vertices_[tri.vertices[0]]);

    if (d01 >= d12 && d01 >= d20) {
      a = tri.vertices[0]; b = tri.vertices[1]; c = tri.vertices[2];
    } else if (d12 >= d01 && d12 >= d20) {
      a = tri.vertices[1]; b = tri.vertices[2]; c = tri.vertices[0];
    } else {
      a = tri.vertices[2]; b = tri.vertices[0]; c = tri.vertices[1];
    }
  }

  void rebuild_edges() {
    std::set<std::pair<size_t, size_t>> eset;
    for (const auto& tri : triangles_) {
      for (size_t i = 0; i < 3; ++i) {
        auto [a, b] = std::minmax(tri.vertices[i], tri.vertices[(i + 1) % 3]);
        eset.insert({a, b});
      }
    }
    edges_.clear();
    edges_.reserve(eset.size());
    for (const auto& [a, b] : eset)
      edges_.push_back({a, b});
  }
};

} // namespace geom
