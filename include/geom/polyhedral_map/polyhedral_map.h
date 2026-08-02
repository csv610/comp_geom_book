#pragma once

#include <geom/core/concepts.h>
#include <geom/core/point.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace geom {

template <scalar T>
class PolyhedralMap {
public:
  using value_type = T;

  struct HalfEdge {
    size_t origin{};
    size_t twin{};
    size_t next{};
    size_t prev{};
    size_t face{};
  };

  struct Vertex {
    Point<T, 3> pos;
    size_t halfedge{};
  };

  struct Face {
    size_t halfedge{};
  };

  [[nodiscard]] size_t add_vertex(const Point<T, 3>& p) {
    size_t idx = vertices_.size();
    vertices_.push_back({p});
    return idx;
  }

  [[nodiscard]] size_t add_face(std::span<const size_t> vertex_indices) {
    if (vertex_indices.size() < 3)
      throw std::invalid_argument("Face must have at least 3 vertices");

    size_t face_idx = faces_.size();
    faces_.push_back({});

    std::vector<size_t> edge_ids;
    edge_ids.reserve(vertex_indices.size());

    for (size_t i = 0; i < vertex_indices.size(); ++i) {
      size_t org = vertex_indices[i];
      size_t dst = vertex_indices[(i + 1) % vertex_indices.size()];
      size_t he_idx = halfedges_.size();

      halfedges_.push_back({org, std::numeric_limits<size_t>::max(),
                            std::numeric_limits<size_t>::max(),
                            std::numeric_limits<size_t>::max(), face_idx});

      if (i > 0) {
        halfedges_[he_idx].prev = edge_ids[i - 1];
        halfedges_[edge_ids[i - 1]].next = he_idx;
      }

      edge_ids.push_back(he_idx);
    }

    if (!edge_ids.empty()) {
      halfedges_[edge_ids.front()].prev = edge_ids.back();
      halfedges_[edge_ids.back()].next = edge_ids.front();
    }

    faces_[face_idx].halfedge = edge_ids.front();

    for (size_t i = 0; i < vertex_indices.size(); ++i) {
      size_t org = vertex_indices[i];
      size_t dst = vertex_indices[(i + 1) % vertex_indices.size()];
      size_t he = edge_ids[i];

      if (vertices_[org].halfedge == std::numeric_limits<size_t>::max())
        vertices_[org].halfedge = he;

      for (size_t j = 0; j < halfedges_.size(); ++j) {
        if (j == he) continue;
        auto& other = halfedges_[j];
        if (other.origin == dst) {
          size_t other_dst = halfedges_[other.next].origin;
          if (other_dst == org) {
            halfedges_[he].twin = j;
            other.twin = he;
            break;
          }
        }
      }
    }

    return face_idx;
  }

  [[nodiscard]] const std::vector<Vertex>& vertices() const noexcept {
    return vertices_;
  }

  [[nodiscard]] const std::vector<HalfEdge>& halfedges() const noexcept {
    return halfedges_;
  }

  [[nodiscard]] const std::vector<Face>& faces() const noexcept {
    return faces_;
  }

  [[nodiscard]] std::optional<size_t> split_edge(size_t he_idx) {
    if (he_idx >= halfedges_.size()) return std::nullopt;

    auto& he = halfedges_[he_idx];
    size_t twin_idx = he.twin;
    if (twin_idx >= halfedges_.size()) return std::nullopt;
    auto& tw = halfedges_[twin_idx];

    size_t org = he.origin;
    size_t dst = tw.origin;

    Point<T, 3> mid = (vertices_[org].pos + vertices_[dst].pos) / T{2};
    size_t mid_idx = add_vertex(mid);

    size_t he_new = halfedges_.size();
    size_t tw_new = halfedges_.size() + 1;

    halfedges_.push_back({mid_idx, twin_idx, he.next, he_idx, he.face});
    halfedges_.push_back({mid_idx, he_idx, tw.next, twin_idx, tw.face});

    he.next = he_new;
    tw.next = tw_new;

    auto update_prev = [&](size_t prev_idx, size_t old_next, size_t new_next) {
      if (prev_idx < halfedges_.size())
        halfedges_[prev_idx].next = new_next;
    };
    update_prev(halfedges_[he_new].prev, he_new, he_new);
    update_prev(halfedges_[tw_new].prev, tw_new, tw_new);

    return mid_idx;
  }

  [[nodiscard]] std::optional<size_t> contract_edge(size_t he_idx) {
    if (he_idx >= halfedges_.size()) return std::nullopt;

    auto& he = halfedges_[he_idx];
    size_t twin_idx = he.twin;
    if (twin_idx >= halfedges_.size()) return std::nullopt;

    size_t keep = he.origin;
    size_t remove = halfedges_[twin_idx].origin;

    auto reconnect = [&](size_t orig_origin, size_t new_origin) {
      for (auto& he2 : halfedges_) {
        if (he2.origin == orig_origin)
          he2.origin = new_origin;
      }
    };

    reconnect(remove, keep);

    halfedges_[he_idx].twin = std::numeric_limits<size_t>::max();
    halfedges_[twin_idx].twin = std::numeric_limits<size_t>::max();

    return keep;
  }

  [[nodiscard]] int euler_characteristic() const noexcept {
    int V = static_cast<int>(vertices_.size());
    int E = static_cast<int>(halfedges_.size()) / 2;
    int F = static_cast<int>(faces_.size());
    return V - E + F;
  }

  [[nodiscard]] PolyhedralMap dual_map() const {
    PolyhedralMap dual;

    std::unordered_map<size_t, size_t> face_to_vertex;
    for (size_t fi = 0; fi < faces_.size(); ++fi) {
      Point<T, 3> center{T{0}};
      size_t count = 0;
      size_t he = faces_[fi].halfedge;
      size_t cur = he;
      do {
        center = center + vertices_[halfedges_[cur].origin].pos;
        ++count;
        cur = halfedges_[cur].next;
      } while (cur != he);
      center = center / static_cast<T>(count);
      size_t vi = dual.add_vertex(center);
      face_to_vertex[fi] = vi;
    }

    for (size_t ei = 0; ei < halfedges_.size(); ++ei) {
      const auto& he = halfedges_[ei];
      size_t twin_idx = he.twin;
      if (twin_idx >= halfedges_.size()) continue;
      if (ei > twin_idx) continue;

      const auto& tw = halfedges_[twin_idx];
      size_t f_face = he.face;
      size_t b_face = tw.face;

      if (f_face < faces_.size() && b_face < faces_.size()) {
        auto fv = face_to_vertex.find(f_face);
        auto bv = face_to_vertex.find(b_face);
        if (fv != face_to_vertex.end() && bv != face_to_vertex.end()) {
          dual.add_face(std::vector{fv->second, bv->second});
        }
      }
    }

    return dual;
  }

private:
  std::vector<Vertex> vertices_;
  std::vector<HalfEdge> halfedges_;
  std::vector<Face> faces_;
};

} // namespace geom
