#pragma once

#include <geom/core/point.h>
#include <geom/core/vector.h>
#include <geom/core/matrix.h>
#include <geom/core/concepts.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <queue>
#include <ranges>
#include <span>
#include <stdexcept>
#include <vector>

namespace geom {

template <scalar T>
class Polytope {
public:
  using value_type = T;

  Polytope() = default;

  static Polytope from_v_representation(std::span<const Point<T, 3>> vertices) {
    Polytope p;
    p.vertices_.assign(vertices.begin(), vertices.end());
    return p;
  }

  static Polytope from_h_representation(
      const Matrix<T, 3, 3>& halfspaces,
      const Vector<T, 3>& bounds) {
    Polytope p;
    p.halfspaces_ = halfspaces;
    p.bounds_ = bounds;
    return p;
  }

  [[nodiscard]] std::span<const Point<T, 3>> vertices() const noexcept {
    return vertices_;
  }

  [[nodiscard]] std::vector<std::vector<size_t>> face_lattice() const {
    if (vertices_.empty()) return {};

    std::vector<std::vector<size_t>> lattice;
    std::vector<bool> visited(vertices_.size(), false);
    std::vector<std::vector<size_t>> adj(vertices_.size());

    for (size_t i = 0; i < vertices_.size(); ++i)
      for (size_t j = i + 1; j < vertices_.size(); ++j)
        if (is_edge(i, j)) {
          adj[i].push_back(j);
          adj[j].push_back(i);
        }

    std::vector<size_t> face;
    std::function<void(size_t, size_t)> find_cycles = [&](size_t start, size_t cur) {
      if (face.size() >= 3 && cur == start) {
        lattice.push_back(face);
        return;
      }
      if (visited[cur]) return;
      visited[cur] = true;
      face.push_back(cur);
      for (size_t n : adj[cur])
        if (n >= start || face.size() < 2)
          find_cycles(start, n);
      face.pop_back();
      visited[cur] = false;
    };

    for (size_t i = 0; i < vertices_.size(); ++i) {
      face.clear();
      find_cycles(i, i);
    }

    auto cmp = [](const auto& a, const auto& b) { return a.size() < b.size(); };
    std::ranges::sort(lattice, cmp);
    auto [fe, le] = std::ranges::unique(lattice);
    lattice.erase(fe, le);
    return lattice;
  }

  [[nodiscard]] bool is_vertex(const Point<T, 3>& p) const {
    return std::ranges::find(vertices_, p) != vertices_.end();
  }

  [[nodiscard]] bool contains(const Point<T, 3>& p) const {
    if (!vertices_.empty()) {
      return contains_convex(p);
    }
    if (halfspaces_) {
      return contains_halfspace(p);
    }
    return false;
  }

  [[nodiscard]] std::optional<Polytope> polar() const {
    if (vertices_.empty()) return std::nullopt;

    if (!contains_origin()) return std::nullopt;

    std::vector<Point<T, 3>> dual_verts;
    auto faces = face_lattice();
    for (const auto& f : faces) {
      if (f.size() < 3) continue;
      auto normal = face_normal(f);
      if (!normal) continue;
      T d = T{0};
      for (size_t vi : f)
        d = std::max(d, normal->dot(vertices_[vi]));
      if (approx_zero(d)) continue;
      T inv_d = T{1} / d;
      dual_verts.push_back(Point<T, 3>{
          normal->x() * inv_d,
          normal->y() * inv_d,
          normal->z() * inv_d});
    }

    Polytope result;
    result.vertices_ = std::move(dual_verts);
    return result;
  }

private:
  std::vector<Point<T, 3>> vertices_;
  std::optional<Matrix<T, 3, 3>> halfspaces_;
  std::optional<Vector<T, 3>> bounds_;

  [[nodiscard]] bool is_edge(size_t i, size_t j) const {
    if (vertices_.size() < 2) return false;
    auto mid = (vertices_[i] + vertices_[j]) / T{2};
    return approx_on_boundary(mid);
  }

  [[nodiscard]] bool approx_on_boundary(const Point<T, 3>& p) const {
    auto faces = const_cast<Polytope*>(this)->face_lattice();
    for (const auto& f : faces) {
      if (f.size() < 3) continue;
      auto n = const_cast<Polytope*>(this)->face_normal(f);
      if (!n) continue;
      T d = n->dot(p);
      T face_d = T{0};
      for (size_t vi : f)
        face_d = std::max(face_d, n->dot(vertices_[vi]));
      if (approx_equal(d, face_d)) return true;
    }
    return false;
  }

  [[nodiscard]] std::optional<Vector<T, 3>> face_normal(const std::vector<size_t>& f) const {
    if (f.size() < 3) return {};
    auto e1 = Vector<T, 3>(vertices_[f[1]] - vertices_[f[0]]);
    auto e2 = Vector<T, 3>(vertices_[f[2]] - vertices_[f[0]]);
    auto n = cross(e1, e2);
    T len = n.norm();
    if (approx_zero(len)) return {};
    return n / len;
  }

  [[nodiscard]] bool contains_convex(const Point<T, 3>& p) const {
    for (const auto& v : vertices_)
      if (approx_equal(v, p)) return true;

    auto faces = const_cast<Polytope*>(this)->face_lattice();
    for (const auto& f : faces) {
      if (f.size() < 3) continue;
      auto n = const_cast<Polytope*>(this)->face_normal(f);
      if (!n) continue;
      T d = T{0};
      for (size_t vi : f)
        d = std::max(d, n->dot(vertices_[vi]));
      if (n->dot(p) > d + epsilon<T>) return false;
    }
    return true;
  }

  [[nodiscard]] bool contains_halfspace(const Point<T, 3>& p) const {
    if (!halfspaces_ || !bounds_) return false;
    for (size_t i = 0; i < 3; ++i) {
      T d = T{0};
      for (size_t j = 0; j < 3; ++j)
        d += (*halfspaces_)(i, j) * p[j];
      if (d > (*bounds_)[i] + epsilon<T>) return false;
    }
    return true;
  }

  [[nodiscard]] bool contains_origin() const {
    Point<T, 3> origin{T{0}};
    return contains(origin);
  }
};

template <scalar T>
[[nodiscard]] int euler_characteristic(const Polytope<T>& p) {
  auto lattice = p.face_lattice();
  if (lattice.empty()) return 0;

  size_t V = p.vertices().size();
  size_t E = 0;
  size_t F = 0;

  std::vector<std::pair<size_t, size_t>> edges;
  for (const auto& face : lattice) {
    ++F;
    for (size_t i = 0; i < face.size(); ++i) {
      size_t a = face[i];
      size_t b = face[(i + 1) % face.size()];
      if (a > b) std::swap(a, b);
      edges.push_back({a, b});
    }
  }

  std::ranges::sort(edges);
  auto [fe, le] = std::ranges::unique(edges);
  edges.erase(fe, le);
  E = edges.size();

  return static_cast<int>(V) - static_cast<int>(E) + static_cast<int>(F);
}

} // namespace geom
