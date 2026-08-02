#pragma once

#include <geom/core/point.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <queue>
#include <ranges>
#include <vector>

namespace geom {

template <scalar T>
struct VoronoiVertex {
  Point<T, 2> point;
  size_t index = 0;
  auto operator<=>(const VoronoiVertex&) const = default;
};

template <scalar T>
struct VoronoiEdge {
  size_t left_site;
  size_t right_site;
  std::optional<size_t> start_vertex;
  std::optional<size_t> end_vertex;

  [[nodiscard]] bool is_finite() const noexcept {
    return start_vertex.has_value() && end_vertex.has_value();
  }
  [[nodiscard]] bool is_ray() const noexcept {
    return start_vertex.has_value() != end_vertex.has_value();
  }
};

template <scalar T>
struct VoronoiCell {
  size_t site_index;
  std::vector<size_t> edge_indices;
};

template <scalar T>
struct VoronoiDiagram {
  std::vector<Point<T, 2>> sites;
  std::vector<VoronoiVertex<T>> vertices;
  std::vector<VoronoiEdge<T>> edges;
  std::vector<VoronoiCell<T>> cells;
};

namespace detail {

template <scalar T>
[[nodiscard]] T parabola_x(T px, T py, T x, T sweep) noexcept {
  auto dx = x - px;
  auto d = T{2} * (py - sweep);
  if (approx_zero(d)) return std::numeric_limits<T>::max();
  return dx * dx / d + (py + sweep) / T{2};
}

template <scalar T>
[[nodiscard]] Point<T, 2> circumcenter(const Point<T, 2>& a,
                                        const Point<T, 2>& b,
                                        const Point<T, 2>& c) noexcept {
  auto D = T{2} * (a.x() * (b.y() - c.y()) + b.x() * (c.y() - a.y()) +
                    c.x() * (a.y() - b.y()));
  if (approx_zero(D)) return (a + b) / T{2};
  auto a2 = a.x() * a.x() + a.y() * a.y();
  auto b2 = b.x() * b.x() + b.y() * b.y();
  auto c2 = c.x() * c.x() + c.y() * c.y();
  return { (a2 * (b.y() - c.y()) + b2 * (c.y() - a.y()) + c2 * (a.y() - b.y())) / D,
           (a2 * (c.x() - b.x()) + b2 * (a.x() - c.x()) + c2 * (b.x() - a.x())) / D };
}

template <scalar T>
[[nodiscard]] T circle_bottom_y(const Point<T, 2>& a, const Point<T, 2>& b,
                                 const Point<T, 2>& c) noexcept {
  auto cen = circumcenter(a, b, c);
  return cen.y() - cen.distance(a);
}

struct BNode {
  enum Type : uint8_t { ARC, BP } type;
  size_t site_idx;
  struct { size_t l, r; size_t edge; } bp_data;
  BNode *left{}, *right{}, *parent{};

  static BNode* make_arc(size_t s) { auto* n = new BNode; n->type = ARC; n->site_idx = s; return n; }
  static BNode* make_bp(size_t l, size_t r, size_t e) {
    auto* n = new BNode; n->type = BP; n->bp_data = {l, r, e}; return n;
  }
};

template <scalar T>
struct Beach {
  BNode* root = nullptr;
  std::vector<BNode*> pool;
  T sweep_y{};
  size_t next_eid = 0;

  ~Beach() { for (auto* n : pool) delete n; }

  BNode* a(size_t s) { auto* n = BNode::make_arc(s); pool.push_back(n); return n; }
  BNode* bp_node(size_t l, size_t r, size_t e) {
    auto* n = BNode::make_bp(l, r, e); pool.push_back(n); return n;
  }

  void set_root(BNode* n) { root = n; if (n) n->parent = nullptr; }

  void replace(BNode* old, BNode* nu) {
    nu->parent = old->parent;
    if (!old->parent) root = nu;
    else if (old->parent->left == old) old->parent->left = nu;
    else old->parent->right = nu;
  }

  BNode* find_arc(T x, const Point<T, 2>* site_pts) const noexcept {
    if (!root) return nullptr;
    auto* cur = root;
    while (cur->type == BNode::BP) {
      auto& pl = site_pts[cur->bp_data.l];
      auto& pr = site_pts[cur->bp_data.r];
      auto yl = parabola_x(pl.x(), pl.y(), x, sweep_y);
      auto yr = parabola_x(pr.x(), pr.y(), x, sweep_y);
      cur = (yl < yr) ? cur->left : cur->right;
    }
    return cur;
  }

  static BNode* leftmost(BNode* n) noexcept {
    while (n && n->left) n = n->left; return n;
  }
  static BNode* rightmost(BNode* n) noexcept {
    while (n && n->right) n = n->right; return n;
  }

  static BNode* pred(BNode* n) noexcept {
    if (n->left) return rightmost(n->left);
    auto* p = n->parent;
    while (p && n == p->left) { n = p; p = p->parent; }
    return p;
  }
  static BNode* succ(BNode* n) noexcept {
    if (n->right) return leftmost(n->right);
    auto* p = n->parent;
    while (p && n == p->right) { n = p; p = p->parent; }
    return p;
  }

  void split(BNode* arc, size_t ns, size_t e1, size_t e2,
             BNode*& new_arc, BNode*& right_arc) {
    auto os = arc->site_idx;
    right_arc = a(os);
    new_arc = a(ns);
    auto* rbp = bp_node(ns, os, e2);
    auto* lbp = bp_node(os, ns, e1);

    lbp->left = arc; arc->parent = lbp;
    lbp->right = rbp; rbp->parent = lbp;
    rbp->left = new_arc; new_arc->parent = rbp;
    rbp->right = right_arc; right_arc->parent = rbp;

    replace(arc, lbp);
  }

  void remove_arc(BNode* mid, size_t a_site, size_t c_site,
                  size_t ne, BNode*& la, BNode*& ra) {
    la = pred(mid); ra = succ(mid);

    BNode* bp_ab = nullptr;
    BNode* bp_bc = nullptr;

    auto* cur = mid;
    while (cur->parent && (!bp_ab || !bp_bc)) {
      bool was_left = (cur == cur->parent->left);
      cur = cur->parent;
      if (was_left) { if (!bp_bc) bp_bc = cur; }
      else { if (!bp_ab) bp_ab = cur; }
    }

    if (!bp_ab || !bp_bc) return;

    auto* nb = bp_node(a_site, c_site, ne);
    nb->left = bp_ab->left;
    nb->right = bp_bc->right;
    if (nb->left) nb->left->parent = nb;
    if (nb->right) nb->right->parent = nb;

    size_t d_ab = 0, d_bc = 0;
    for (auto* n = mid; n && n != bp_ab; n = n->parent) ++d_ab;
    for (auto* n = mid; n && n != bp_bc; n = n->parent) ++d_bc;

    replace(d_ab < d_bc ? bp_bc : bp_ab, nb);
  }
};

} // namespace detail

template <scalar T>
VoronoiDiagram<T> fortune_voronoi(std::span<const Point<T, 2>> sites) {
  using detail::Beach;
  using detail::BNode;

  struct Ev {
    T y, x;
    enum : uint8_t { SITE, CIRCLE } tag;
    size_t idx;       // site idx for SITE, circle id for CIRCLE
    size_t a{}, b{}, c{};
    Point<T, 2> center;

    struct Gt { bool operator()(const Ev& p, const Ev& q) const noexcept {
      if (approx_equal(p.y, q.y, epsilon<T>)) return p.x > q.x;
      return p.y > q.y;
    }};
  };

  VoronoiDiagram<T> res;
  res.sites.assign(sites.begin(), sites.end());
  size_t n = sites.size();
  if (n == 0) return res;
  if (n == 1) { res.cells.push_back({0, {}}); return res; }
  if (n == 2) {
    res.edges.push_back({0, 1, {}, {}});
    res.cells.resize(2);
    res.cells[0].site_index = 0; res.cells[0].edge_indices.push_back(0);
    res.cells[1].site_index = 1; res.cells[1].edge_indices.push_back(0);
    return res;
  }

  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  std::ranges::sort(order, [&](auto a, auto b) {
    auto& pa = sites[a], & pb = sites[b];
    if (approx_equal(pa.y(), pb.y(), epsilon<T>)) return pa.x() < pb.x();
    return pa.y() > pb.y();
  });

  Beach<T> bl;
  bl.set_root(bl.a(order[0]));
  bl.sweep_y = sites[order[0]].y();

  auto pq_greater = [](const Ev& p, const Ev& q) {
    if (approx_equal(p.y, q.y, epsilon<T>)) return p.x > q.x;
    return p.y > q.y;
  };
  std::priority_queue<Ev, std::vector<Ev>, decltype(pq_greater)> pq(pq_greater);

  size_t ce_counter = 1;

  for (size_t i = 1; i < order.size(); ++i) {
    auto& pt = sites[order[i]];
    pq.push({pt.y(), pt.x(), Ev::SITE, order[i]});
  }

  std::vector<size_t> arc_ce_id(n, 0);

  auto schedule_circle = [&](BNode* arc) {
    if (!arc || arc->type != BNode::ARC) return;
    auto* l = Beach<T>::pred(arc);
    auto* r = Beach<T>::succ(arc);
    if (!l || !r) return;

    size_t a = l->site_idx, b = arc->site_idx, c = r->site_idx;
    if (a == b || b == c || a == c) return;

    auto& pa = sites[a]; auto& pb = sites[b]; auto& pc = sites[c];
    if (orientation(pa, pb, pc) >= T{0}) return;

    auto by = detail::circle_bottom_y(pa, pb, pc);
    if (by >= bl.sweep_y) return;

    auto cen = detail::circumcenter(pa, pb, pc);
    size_t cid = ce_counter++;
    arc_ce_id[b] = cid;
    pq.push({by, cen.x(), Ev::CIRCLE, cid, a, b, c, cen});
  };

  auto add_vertex = [&](const Point<T, 2>& p) -> size_t {
    size_t vi = res.vertices.size();
    res.vertices.push_back({p, vi});
    return vi;
  };
  auto add_edge = [&](size_t l, size_t r) -> size_t {
    size_t ei = res.edges.size();
    res.edges.push_back({l, r, {}, {}});
    return ei;
  };

  while (!pq.empty()) {
    auto ev = pq.top(); pq.pop();
    bl.sweep_y = ev.y;

    if (ev.tag == Ev::SITE) {
      size_t idx = ev.idx;
      auto* above = bl.find_arc(sites[idx].x(), sites.data());
      if (!above) continue;

      size_t old = above->site_idx;
      auto e1 = add_edge(old, idx);
      auto e2 = add_edge(idx, old);

      BNode *na = nullptr, *ra = nullptr;
      bl.split(above, idx, e1, e2, na, ra);

      arc_ce_id[old] = 0;

      auto* lp = Beach<T>::pred(na);
      auto* rp = Beach<T>::succ(na);
      if (lp) { arc_ce_id[lp->site_idx] = 0; schedule_circle(lp); }
      if (rp) { arc_ce_id[rp->site_idx] = 0; schedule_circle(rp); }
      schedule_circle(na);

    } else {
      size_t b = ev.b;
      if (arc_ce_id[b] != ev.idx) continue;

      auto vi = add_vertex(ev.center);

      BNode* mid = nullptr;
      {
        std::vector<BNode*> stack{bl.root};
        while (!stack.empty()) {
          auto* n = stack.back(); stack.pop_back();
          if (n->type == BNode::ARC && n->site_idx == b) { mid = n; break; }
          if (n->left) stack.push_back(n->left);
          if (n->right) stack.push_back(n->right);
        }
      }
      if (!mid) continue;

      arc_ce_id[b] = 0;

      for (auto& ed : res.edges) {
        auto m = [&](size_t s1, size_t s2) {
          return (ed.left_site == s1 && ed.right_site == s2) ||
                 (ed.left_site == s2 && ed.right_site == s1);
        };
        if (m(ev.a, b) || m(b, ev.c)) {
          if (!ed.start_vertex) ed.start_vertex = vi;
          else if (!ed.end_vertex) ed.end_vertex = vi;
        }
      }

      auto ne = add_edge(ev.a, ev.c);
      res.edges[ne].start_vertex = vi;

      BNode *la = nullptr, *ra = nullptr;
      bl.remove_arc(mid, ev.a, ev.c, ne, la, ra);

      if (la) { arc_ce_id[la->site_idx] = 0; schedule_circle(la); }
      if (ra) { arc_ce_id[ra->site_idx] = 0; schedule_circle(ra); }
    }
  }

  for (auto& e : res.edges) {
    if (!e.start_vertex && !e.end_vertex) {
      auto& pa = res.sites[e.left_site], & pb = res.sites[e.right_site];
      auto mid = (pa + pb) / T{2};
      auto dx = pb.x() - pa.x(), dy = pb.y() - pa.y();
      e.start_vertex = add_vertex({mid.x() + dy * T{1000}, mid.y() - dx * T{1000}});
      e.end_vertex = add_vertex({mid.x() - dy * T{1000}, mid.y() + dx * T{1000}});
    } else if (!e.start_vertex) {
      auto& pa = res.sites[e.left_site], & pb = res.sites[e.right_site];
      auto& v = res.vertices[*e.end_vertex].point;
      auto dx = pb.x() - pa.x(), dy = pb.y() - pa.y();
      e.start_vertex = add_vertex({v.x() + dy * T{1000}, v.y() - dx * T{1000}});
    } else if (!e.end_vertex) {
      auto& pa = res.sites[e.left_site], & pb = res.sites[e.right_site];
      auto& v = res.vertices[*e.start_vertex].point;
      auto dx = pb.x() - pa.x(), dy = pb.y() - pa.y();
      e.end_vertex = add_vertex({v.x() - dy * T{1000}, v.y() + dx * T{1000}});
    }
  }

  res.cells.resize(n);
  for (size_t i = 0; i < n; ++i) res.cells[i].site_index = i;
  for (size_t ei = 0; ei < res.edges.size(); ++ei) {
    auto& e = res.edges[ei];
    if (e.left_site < n) res.cells[e.left_site].edge_indices.push_back(ei);
    if (e.right_site < n) res.cells[e.right_site].edge_indices.push_back(ei);
  }

  return res;
}

} // namespace geom
