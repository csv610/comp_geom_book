#pragma once

#include <geom/core/point.h>
#include <geom/voronoi/fortune.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <random>
#include <ranges>
#include <vector>

namespace geom {

template <scalar T>
struct Triangle {
  size_t v[3]{};
  size_t t[3]{};

  static constexpr size_t npos = static_cast<size_t>(-1);

  constexpr Triangle() noexcept {
    t[0] = t[1] = t[2] = npos;
  }

  constexpr Triangle(size_t a, size_t b, size_t c) noexcept : v{a, b, c} {
    t[0] = t[1] = t[2] = npos;
  }

  [[nodiscard]] constexpr bool has_vertex(size_t vi) const noexcept {
    return v[0] == vi || v[1] == vi || v[2] == vi;
  }

  [[nodiscard]] constexpr size_t edge_slot(size_t a, size_t b) const noexcept {
    for (size_t i = 0; i < 3; ++i) {
      size_t j = (i + 1) % 3;
      if ((v[i] == a && v[j] == b) || (v[i] == b && v[j] == a))
        return i;
    }
    return npos;
  }
};

template <scalar T>
struct DelaunayTriangulation {
  std::vector<Point<T, 2>> vertices;
  std::vector<Triangle<T>> triangles;

  static constexpr size_t npos = Triangle<T>::npos;

  struct Edge {
    size_t v0, v1;
    size_t tri_left, tri_right;
  };

  [[nodiscard]] std::vector<Edge> edges() const noexcept {
    std::vector<Edge> result;
    for (size_t ti = 0; ti < triangles.size(); ++ti) {
      auto& tri = triangles[ti];
      for (size_t i = 0; i < 3; ++i) {
        size_t j = (i + 1) % 3;
        if (tri.v[i] < tri.v[j] || tri.t[i] == npos) {
          Edge e{tri.v[i], tri.v[j], npos, npos};
          if (tri.t[i] == npos) {
            e.tri_left = ti;
          } else {
            if (tri.v[i] < tri.v[j]) {
              e.tri_left = ti;
              e.tri_right = tri.t[i];
            } else {
              e.tri_left = tri.t[i];
              e.tri_right = ti;
            }
          }
          result.push_back(e);
        }
      }
    }
    return result;
  }
};

namespace detail {

template <scalar T>
[[nodiscard]] constexpr T orient(const Point<T, 2>& a, const Point<T, 2>& b,
                                  const Point<T, 2>& c) noexcept {
  return cross(b - a, c - a);
}

template <scalar T>
[[nodiscard]] constexpr bool incircle(const Point<T, 2>& a, const Point<T, 2>& b,
                                       const Point<T, 2>& c,
                                       const Point<T, 2>& p) noexcept {
  auto adx = a.x() - p.x(), ady = a.y() - p.y();
  auto bdx = b.x() - p.x(), bdy = b.y() - p.y();
  auto cdx = c.x() - p.x(), cdy = c.y() - p.y();
  auto ad2 = adx * adx + ady * ady;
  auto bd2 = bdx * bdx + bdy * bdy;
  auto cd2 = cdx * cdx + cdy * cdy;

  auto val = adx * (bdy * cd2 - bd2 * cdy) +
             ady * (bd2 * cdx - bdx * cd2) +
             ad2 * (bdx * cdy - bdy * cdx);

  auto o = orient(a, b, c);
  if (o > T{0}) return val >= T{0};
  if (o < T{0}) return val <= T{0};
  return false;
}

template <scalar T>
void bowyer_watson(std::span<const Point<T, 2>> points,
                   DelaunayTriangulation<T>& dt) {
  using Tri = Triangle<T>;
  size_t n = points.size();
  if (n == 0) return;

  dt.vertices.assign(points.begin(), points.end());

  T min_x = points[0].x(), max_x = points[0].x();
  T min_y = points[0].y(), max_y = points[0].y();
  for (auto& p : points) {
    min_x = std::min(min_x, p.x()); max_x = std::max(max_x, p.x());
    min_y = std::min(min_y, p.y()); max_y = std::max(max_y, p.y());
  }
  T dx = max_x - min_x;
  T dy = max_y - min_y;
  if (approx_zero(dx)) dx = T{1};
  if (approx_zero(dy)) dy = T{1};
  T d = std::max(dx, dy) * T{20};

  auto sx = min_x + dx / T{2};
  Point<T, 2> s1{min_x - d, min_y - d};
  Point<T, 2> s2{max_x + d, min_y - d};
  Point<T, 2> s3{sx, max_y + d};

  size_t sv[3] = {n, n + 1, n + 2};
  dt.vertices.push_back(s1);
  dt.vertices.push_back(s2);
  dt.vertices.push_back(s3);

  dt.triangles.push_back(Tri(sv[0], sv[1], sv[2]));

  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  std::ranges::shuffle(order, std::mt19937{42});

  for (size_t idx : order) {
    auto& pt = dt.vertices[idx];

    size_t start_tri = dt.triangles.size() - 1;
    {
      size_t cur = start_tri;
      std::vector<bool> visited(dt.triangles.size(), false);
      for (size_t iter = 0; iter < dt.triangles.size(); ++iter) {
        if (visited[cur]) break;
        visited[cur] = true;
        auto& tri = dt.triangles[cur];
        int best = -1;
        for (size_t i = 0; i < 3; ++i) {
          size_t j = (i + 1) % 3;
          if (orient(dt.vertices[tri.v[i]], dt.vertices[tri.v[j]], pt) < T{0}) {
            best = static_cast<int>(i);
            break;
          }
        }
        if (best >= 0 && tri.t[best] != Tri::npos) {
          cur = tri.t[best];
        } else {
          start_tri = cur;
          break;
        }
      }
    }

    std::vector<bool> bad(dt.triangles.size(), false);
    std::vector<size_t> bad_list;
    std::vector<size_t> stack{start_tri};

    while (!stack.empty()) {
      auto ti = stack.back(); stack.pop_back();
      if (ti == Tri::npos || bad[ti]) continue;
      auto& tri = dt.triangles[ti];
      if (!incircle(dt.vertices[tri.v[0]], dt.vertices[tri.v[1]],
                    dt.vertices[tri.v[2]], pt))
        continue;
      bad[ti] = true;
      bad_list.push_back(ti);
      for (auto adj : tri.t)
        if (adj != Tri::npos && !bad[adj])
          stack.push_back(adj);
    }

    struct Bdr { size_t a, b, adj_tri; int adj_slot; };
    std::vector<Bdr> boundary;

    for (auto ti : bad_list) {
      auto& tri = dt.triangles[ti];
      for (size_t i = 0; i < 3; ++i) {
        auto adj = tri.t[i];
        if (adj == Tri::npos || !bad[adj]) {
          size_t slot = i;
          if (adj != Tri::npos && !bad[adj]) {
            auto e = dt.triangles[adj].edge_slot(tri.v[i], tri.v[(i + 1) % 3]);
            if (e != Tri::npos) slot = e;
          }
          boundary.push_back({tri.v[i], tri.v[(i + 1) % 3], adj, static_cast<int>(slot)});
        }
      }
    }

    {
      std::vector<size_t> remap(dt.triangles.size(), Tri::npos);
      size_t write = 0;
      for (size_t r = 0; r < dt.triangles.size(); ++r) {
        if (bad[r]) continue;
        remap[r] = write;
        if (write != r)
          dt.triangles[write] = dt.triangles[r];
        ++write;
      }
      dt.triangles.resize(write);
      for (auto& tri : dt.triangles)
        for (auto& a : tri.t)
          if (a != Tri::npos && !bad[a])
            a = remap[a];
          else
            a = Tri::npos;
      for (auto& be : boundary)
        if (be.adj_tri != Tri::npos)
          be.adj_tri = remap[be.adj_tri];
    }

    std::map<std::pair<size_t, size_t>, size_t> edge_to_tri;

    for (auto& be : boundary) {
      Tri new_tri(be.a, be.b, idx);
      size_t new_ti = dt.triangles.size();
      dt.triangles.push_back(new_tri);

      if (be.adj_tri != Tri::npos) {
        dt.triangles[be.adj_tri].t[be.adj_slot] = new_ti;
        dt.triangles[new_ti].t[0] = be.adj_tri;
      }

      for (size_t k = 0; k < 3; ++k) {
        size_t k1 = (k + 1) % 3;
        auto& t = dt.triangles[new_ti];
        if (t.v[k] != idx && t.v[k1] != idx) continue;
        auto key = std::pair{std::min(t.v[k], t.v[k1]),
                             std::max(t.v[k], t.v[k1])};
        auto it = edge_to_tri.find(key);
        if (it != edge_to_tri.end()) {
          auto other = it->second;
          t.t[k] = other;
          auto es = dt.triangles[other].edge_slot(t.v[k], t.v[k1]);
          if (es != Tri::npos) dt.triangles[other].t[es] = new_ti;
          edge_to_tri.erase(it);
        } else {
          edge_to_tri[key] = new_ti;
        }
      }
    }
  }

  {
    std::vector<bool> keep(dt.triangles.size(), true);
    for (size_t ti = 0; ti < dt.triangles.size(); ++ti)
      if (dt.triangles[ti].has_vertex(n) || dt.triangles[ti].has_vertex(n + 1) ||
          dt.triangles[ti].has_vertex(n + 2))
        keep[ti] = false;
    std::vector<size_t> remap(dt.triangles.size(), Tri::npos);
    size_t write = 0;
    for (size_t read = 0; read < dt.triangles.size(); ++read) {
      if (!keep[read]) continue;
      remap[read] = write;
      if (write != read) dt.triangles[write] = dt.triangles[read];
      ++write;
    }
    dt.triangles.resize(write);
    for (auto& tri : dt.triangles)
      for (auto& a : tri.t)
        if (a != Tri::npos && keep[a])
          a = remap[a];
        else
          a = Tri::npos;
  }

  dt.vertices.pop_back();
  dt.vertices.pop_back();
  dt.vertices.pop_back();
}

} // namespace detail

template <scalar T>
[[nodiscard]] DelaunayTriangulation<T> delaunay_triangulation(
    std::span<const Point<T, 2>> points) {
  DelaunayTriangulation<T> dt;
  detail::bowyer_watson(points, dt);
  return dt;
}

template <scalar T>
[[nodiscard]] VoronoiDiagram<T> to_voronoi(const DelaunayTriangulation<T>& dt) {
  VoronoiDiagram<T> vd;
  vd.sites.assign(dt.vertices.begin(), dt.vertices.end());
  vd.cells.resize(dt.vertices.size());
  for (size_t i = 0; i < dt.vertices.size(); ++i)
    vd.cells[i].site_index = i;

  for (size_t ti = 0; ti < dt.triangles.size(); ++ti) {
    auto& tri = dt.triangles[ti];
    auto cen = detail::circumcenter(
        dt.vertices[tri.v[0]], dt.vertices[tri.v[1]], dt.vertices[tri.v[2]]);
    vd.vertices.push_back({cen, ti});
  }

  for (size_t ti = 0; ti < dt.triangles.size(); ++ti) {
    auto& tri = dt.triangles[ti];
    for (size_t i = 0; i < 3; ++i) {
      size_t adj = tri.t[i];
      size_t ls = tri.v[i], rs = tri.v[(i + 1) % 3];
      if (adj != DelaunayTriangulation<T>::npos && adj > ti) {
        size_t ei = vd.edges.size();
        vd.edges.push_back({ls, rs, ti, adj});
        vd.cells[ls].edge_indices.push_back(ei);
        vd.cells[rs].edge_indices.push_back(ei);
      }
    }
  }

  for (auto& e : vd.edges) {
    if (!e.end_vertex) {
      auto& pa = vd.sites[e.left_site];
      auto& pb = vd.sites[e.right_site];
      auto& vp = vd.vertices[*e.start_vertex].point;
      auto dx = pb.x() - pa.x(), dy = pb.y() - pa.y();
      Point<T, 2> far_pt{vp.x() - dy * T{1000}, vp.y() + dx * T{1000}};
      vd.vertices.push_back({far_pt, vd.vertices.size()});
      e.end_vertex = vd.vertices.size() - 1;
    }
  }

  return vd;
}

} // namespace geom
