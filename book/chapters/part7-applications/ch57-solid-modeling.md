# Chapter 57: Solid Modeling

## 57.1 Introduction

Solid modeling deals with the representation, manipulation, and analysis of three-dimensional solid objects. The two dominant representations are **Constructive Solid Geometry** (CSG) and **Boundary Representation** (B-rep). Boolean operations on solids (union, intersection, difference) are central.

## 57.2 Constructive Solid Geometry

CSG represents solids as Boolean combinations of primitive solids (cubes, spheres, cylinders, tori) combined via set operations ($\cup$, $\cap$, $\setminus$). The representation is a binary tree where leaves are primitives and internal nodes are rigid motions or Boolean operations.

## 57.3 Boundary Representation

B-rep stores a solid as a closed polyhedral surface: vertices, edges, and faces with incidence relationships. The **Euler–Poincaré formula** for a polyhedron of genus $g$ is:

\[
V - E + F = 2 - 2g
\]

### 57.3.1 Half-Edge Data Structure

The **half-edge** (or doubly-connected edge list) structure stores each undirected edge as two directed half-edges with opposite orientations, enabling constant-time traversal of face boundaries.

## 57.4 Polyhedral Boolean Operations

Boolean operations on polyhedra are computed via:
1. Intersect all edges with all faces to split at intersection points
2. Reclassify faces according to the desired operation
3. Stitch the result into a valid B-rep

## 57.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/plane>
#include <geom/triangle>
#include <geom/polygon>
#include <geom/mesh>
#include <vector>
#include <optional>
#include <variant>
#include <print>
#include <ranges>
#include <unordered_map>

namespace geom {

// Half-edge data structure
template <std::floating_point T>
class halfedge_mesh {
    struct halfedge {
        int    next;   // next half-edge in face loop
        int    prev;
        int    twin;   // opposite half-edge
        int    face;   // incident face
        int    vertex; // source vertex
        int    edge;   // parent edge
    };

    struct vertex_data { point<T, 3> pos; };
    struct edge_data {};
    struct face_data {};

public:
    int add_vertex(const point<T, 3>& p) {
        int idx = static_cast<int>(vertices_.size());
        vertices_.push_back(p);
        return idx;
    }

    // Add a face given a list of vertex indices
    int add_face(std::span<const int> verts) {
        int n = static_cast<int>(verts.size());
        if (n < 3) return -1;

        std::vector<int> hes(n);
        for (int i = 0; i < n; ++i) {
            hes[i] = static_cast<int>(halfedges_.size());
            halfedges_.push_back({
                .next = -1, .prev = -1, .twin = -1,
                .face = -1, .vertex = verts[i], .edge = -1
            });
        }

        int fid = static_cast<int>(faces_.size());
        faces_.push_back({});

        for (int i = 0; i < n; ++i) {
            halfedges_[hes[i]].next = hes[(i + 1) % n];
            halfedges_[hes[i]].prev = hes[(i + n - 1) % n];
            halfedges_[hes[i]].face = fid;
        }

        return fid;
    }

    // Traverse face boundary with C++23 ranges
    auto face_vertices(int face_id) const {
        return std::views::iota(0) | std::views::take_while([&](int) { return true; })
             | std::views::transform([&](int) {
                   static int he = -1;
                   // Simplified: not a proper range view
                   return point<T, 3>{};
               });
    }

    // Euler characteristic
    int euler_characteristic() const {
        return static_cast<int>(vertices_.size())
             - static_cast<int>(edges_.size())
             + static_cast<int>(faces_.size());
    }

    int genus() const {
        return (2 - euler_characteristic()) / 2;
    }

private:
    std::vector<vertex_data> vertices_;
    std::vector<edge_data>   edges_;
    std::vector<face_data>   faces_;
    std::vector<halfedge>    halfedges_;
};

// CSG node types
template <std::floating_point T>
class csg_node {
public:
    enum class op_type { UNION, INTERSECT, DIFFERENCE, PRIMITIVE, TRANSFORM };

private:
    op_type op_;
    std::unique_ptr<csg_node> left_, right_;
    std::variant<
        std::monostate,
        sphere<T>,
        box<T>,
        cylinder<T>
    > primitive_;
    matrix<T, 4, 4> transform_;

public:
    csg_node(const sphere<T>& s) : op_(op_type::PRIMITIVE), primitive_(s) {}
    csg_node(const box<T>& b)    : op_(op_type::PRIMITIVE), primitive_(b) {}

    static csgNode unite(std::unique_ptr<csg_node> a, std::unique_ptr<csg_node> b) {
        csg_node result;
        result.op_ = op_type::UNION;
        result.left_ = std::move(a);
        result.right_ = std::move(b);
        return result;
    }

    bool contains(const point<T, 3>& p) const {
        switch (op_) {
        case op_type::PRIMITIVE:
            return std::visit([&](const auto& prim) { return prim.contains(p); }, primitive_);
        case op_type::UNION:
            return left_->contains(p) || right_->contains(p);
        case op_type::INTERSECT:
            return left_->contains(p) && right_->contains(p);
        case op_type::DIFFERENCE:
            return left_->contains(p) && !right_->contains(p);
        case op_type::TRANSFORM: {
            // Apply inverse transform and check
            auto inv = inverse(transform_);
            auto q = transform_point(inv, p);
            return left_->contains(q);
        }
        }
        return false;
    }
};

// Polyhedron boolean via plane cutting (simplified)
// Uses the concept of "cutting" a polyhedron by a plane and keeping one side
template <std::floating_point T>
class polyhedron {
    std::vector<point<T, 3>> vertices_;
    std::vector<std::vector<int>> faces_;

public:
    polyhedron() = default;
    polyhedron(std::vector<point<T, 3>> verts, std::vector<std::vector<int>> faces)
        : vertices_(std::move(verts)), faces_(std::move(faces)) {}

    const auto& vertices() const { return vertices_; }
    const auto& faces() const { return faces_; }

    // Cut by plane, keep the side where n·p + d > 0
    polyhedron cut(const plane<T, 3>& pl) const {
        struct clipped_vertex {
            point<T, 3> pos;
            bool        inside;
        };

        std::vector<clipped_vertex> cv;
        for (const auto& v : vertices_) {
            cv.push_back({v, pl.signed_distance(v) >= T{0}});
        }

        std::vector<point<T, 3>> new_verts;
        std::vector<std::vector<int>> new_faces;

        for (const auto& face : faces_) {
            std::vector<int> new_face;
            int m = static_cast<int>(face.size());

            for (int i = 0; i < m; ++i) {
                int curr = face[i];
                int next = face[(i + 1) % m];

                if (cv[curr].inside) new_face.push_back(curr);

                if (cv[curr].inside != cv[next].inside) {
                    // Edge crosses plane — insert intersection point
                    auto seg = segment<T, 3>(vertices_[curr], vertices_[next]);
                    auto hit = intersect(seg, pl);
                    if (hit) {
                        int idx = static_cast<int>(new_verts.size());
                        new_verts.push_back(*hit);
                        new_face.push_back(idx);
                    }
                }
            }

            if (!new_face.empty())
                new_faces.push_back(new_face);
        }

        return polyhedron{std::move(new_verts), std::move(new_faces)};
    }

    // Closed polyhedron check: each edge appears exactly twice
    bool is_closed() const {
        std::map<std::pair<int, int>, int> edge_count;
        for (const auto& face : faces_) {
            int m = static_cast<int>(face.size());
            for (int i = 0; i < m; ++i) {
                int a = face[i], b = face[(i + 1) % m];
                edge_count[{std::min(a, b), std::max(a, b)}]++;
            }
        }
        return std::ranges::all_of(edge_count | std::views::values,
            [](int c) { return c == 2; });
    }
};

} // namespace geom
```

## 57.6 Applications

- **CAD/CAM**: design and manufacturing of mechanical parts
- **3D printing**: slicing and support generation
- **Architecture**: building information modeling (BIM)
- **Medical imaging**: reconstruction of organs from CT/MRI

## References

1. Requicha, A. A. G. Representations for rigid solids: theory, methods, and systems. *ACM Computing Surveys* 12(4):437–464, 1980.
2. Hoffmann, C. M. *Geometric and Solid Modeling*. Morgan Kaufmann, 1989.
3. Mäntylä, M. *An Introduction to Solid Modeling*. Computer Science Press, 1988.
4. Botsch, M. et al. *Polygon Mesh Processing*. AK Peters/CRC Press, 2010.
