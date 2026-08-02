#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>
#include <geom/core/segment.h>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <vector>

namespace geom {
namespace arrangements {

static constexpr size_t npos = static_cast<size_t>(-1);

template <scalar T>
struct Vertex {
  Point<T, 2> point;
  size_t halfedge = npos;
};

template <scalar T>
struct Halfedge {
  size_t origin = npos;
  size_t twin = npos;
  size_t next = npos;
  size_t prev = npos;
  size_t face = npos;
};

template <scalar T>
struct Face {
  size_t outer = npos;
  std::vector<size_t> inner;

  [[nodiscard]] bool is_unbounded() const noexcept { return outer == npos; }
};

template <scalar T>
class Arrangement {
public:
  using value_type = T;

  Arrangement() {
    faces_.push_back(Face<T>{npos, {}});
  }

  [[nodiscard]] std::span<const Vertex<T>> vertices() const noexcept { return vertices_; }
  [[nodiscard]] std::span<const Halfedge<T>> halfedges() const noexcept { return halfedges_; }
  [[nodiscard]] std::span<const Face<T>> faces() const noexcept { return faces_; }

  [[nodiscard]] std::span<Vertex<T>> vertices() noexcept { return vertices_; }
  [[nodiscard]] std::span<Halfedge<T>> halfedges() noexcept { return halfedges_; }
  [[nodiscard]] std::span<Face<T>> faces() noexcept { return faces_; }

  bool insert(const Segment<T, 2>& seg) {
    auto pt_a = seg.a();
    auto pt_b = seg.b();

    size_t v_a = find_or_create_vertex(pt_a);
    size_t v_b = find_or_create_vertex(pt_b);

    std::vector<Intersection> xings = find_intersections(seg);

    if (xings.empty()) {
      insert_edge_no_intersection(v_a, v_b, 0);
      return true;
    }

    std::ranges::sort(xings, {}, [&](const Intersection& ix) {
      return (pt_b - pt_a).dot(ix.point) / seg.squared_length();
    });

    std::vector<size_t> xing_vertices;
    for (auto& x : xings) {
      size_t vx = find_or_create_vertex(x.point);
      xing_vertices.push_back(vx);

      split_halfedge(x.halfedge, vx);
      split_halfedge(halfedges_[x.halfedge].twin, vx);
    }

    size_t prev_v = v_a;
    for (size_t vx : xing_vertices) {
      if (prev_v != vx) {
        insert_edge_no_intersection(prev_v, vx, 0);
      }
      prev_v = vx;
    }
    if (prev_v != v_b) {
      insert_edge_no_intersection(prev_v, v_b, 0);
    }

    return true;
  }

  void insert(std::span<const Segment<T, 2>> segs) {
    for (const auto& seg : segs) {
      insert(seg);
    }
  }

  void insert(std::initializer_list<Segment<T, 2>> segs) {
    for (const auto& seg : segs) {
      insert(seg);
    }
  }

  [[nodiscard]] size_t vertex_count() const noexcept { return vertices_.size(); }
  [[nodiscard]] size_t halfedge_count() const noexcept { return halfedges_.size(); }
  [[nodiscard]] size_t face_count() const noexcept { return faces_.size(); }

private:
  std::vector<Vertex<T>> vertices_;
  std::vector<Halfedge<T>> halfedges_;
  std::vector<Face<T>> faces_;

  struct Intersection {
    size_t halfedge;
    Point<T, 2> point;
  };

  [[nodiscard]] size_t find_or_create_vertex(const Point<T, 2>& pt) noexcept {
    for (size_t i = 0; i < vertices_.size(); ++i) {
      if (vertices_[i].point == pt)
        return i;
    }
    vertices_.push_back({pt, npos});
    return vertices_.size() - 1;
  }

  std::vector<Intersection> find_intersections(const Segment<T, 2>& seg) const {
    std::vector<Intersection> result;
    for (size_t i = 0; i + 1 < halfedges_.size(); i += 2) {
      size_t org = halfedges_[i].origin;
      size_t dst = halfedges_[halfedges_[i].twin].origin;
      if (org == npos || dst == npos) continue;

      Segment<T, 2> existing(vertices_[org].point, vertices_[dst].point);
      auto pt = seg.intersect(existing);
      if (pt && *pt != seg.a() && *pt != seg.b()
          && *pt != vertices_[org].point && *pt != vertices_[dst].point) {
        result.push_back({i, *pt});
      }
    }
    return result;
  }

  size_t insert_edge_no_intersection(size_t v_src, size_t v_tgt, size_t face_idx) {
    size_t h1 = halfedges_.size();
    size_t h2 = h1 + 1;

    Halfedge<T> he1, he2;
    he1.origin = v_src;
    he1.twin = h2;
    he1.next = h2;
    he1.prev = h2;
    he1.face = face_idx;

    he2.origin = v_tgt;
    he2.twin = h1;
    he2.next = h1;
    he2.prev = h1;
    he2.face = face_idx;

    halfedges_.push_back(he1);
    halfedges_.push_back(he2);

    if (vertices_[v_src].halfedge == npos)
      vertices_[v_src].halfedge = h1;
    if (vertices_[v_tgt].halfedge == npos)
      vertices_[v_tgt].halfedge = h2;

    if (face_idx < faces_.size() && faces_[face_idx].outer == npos) {
      faces_[face_idx].outer = h1;
    }

    return h1;
  }

  void split_halfedge(size_t he_idx, size_t v_mid) {
    Halfedge<T>& he = halfedges_[he_idx];
    size_t org_v = he.origin;
    size_t nxt = he.next;
    size_t prv = he.prev;
    size_t f = he.face;

    size_t h_new = halfedges_.size();
    size_t h_twin = h_new + 1;

    Halfedge<T> new_he, new_twin;
    new_he.origin = v_mid;
    new_he.twin = h_twin;
    new_he.next = nxt;
    new_he.prev = npos;
    new_he.face = f;

    new_twin.origin = org_v;
    new_twin.twin = he_idx;
    new_twin.next = npos;
    new_twin.prev = npos;
    new_twin.face = f;

    he.origin = v_mid;
    he.next = h_new;
    he.prev = h_twin;

    if (nxt < halfedges_.size() && halfedges_[nxt].prev == he_idx) {
      halfedges_[nxt].prev = h_new;
    }
    if (prv < halfedges_.size() && halfedges_[prv].next == he_idx) {
      halfedges_[prv].next = h_twin;
    }
    if (faces_[f].outer == he_idx) {
      faces_[f].outer = h_twin;
    }

    new_he.prev = h_twin;
    new_twin.next = nxt;
    new_twin.prev = prv;
    new_twin.origin = org_v;

    halfedges_.push_back(new_he);
    halfedges_.push_back(new_twin);

    if (vertices_[v_mid].halfedge == npos)
      vertices_[v_mid].halfedge = h_new;

    vertices_[v_mid].halfedge = h_new;
  }
};

} // namespace arrangements
} // namespace geom
