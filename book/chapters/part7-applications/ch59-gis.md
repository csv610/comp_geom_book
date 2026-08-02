# Chapter 59: Geographic Information Systems

## 59.1 Introduction

Geographic Information Systems (GIS) manage, analyze, and visualize spatial data. Computational geometry provides the algorithmic foundations for map overlay, spatial indexing, terrain modeling, and network analysis.

## 59.2 Spatial Indexing

**R-trees** are balanced tree structures that index spatial objects by their bounding boxes. Each node stores a bounding box covering all children; insertion chooses the subtree with minimum area enlargement.

### 59.2.1 R-Tree Variants

- **R\*-tree**: minimizes overlap and area with forced reinsertion
- **R+-tree**: partitions space with no overlap between sibling nodes
- **QR-tree**: quad-tree + R-tree hybrid

## 59.3 Map Overlay

Map overlay computes the combinatorial arrangement of two planar subdivisions (layers). The result's faces are intersections of faces from each input. The **plane sweep** algorithm processes segment intersections in $O((n+k)\log n)$ time.

## 59.4 Terrain Modeling

A **digital elevation model** (DEM) is a grid of height samples. The **Triangulated Irregular Network** (TIN) represents terrain as a Delaunay triangulation of irregularly spaced points.

### 59.4.1 Contour Generation

Contours are computed by marching squares on the DEM grid, producing isolines at specified elevation levels.

## 59.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/segment>
#include <geom/polygon>
#include <geom/delaunay>
#include <geom/arrangement>
#include <vector>
#include <span>
#include <optional>
#include <memory>
#include <print>
#include <ranges>
#include <algorithm>
#include <cmath>

namespace geom {

// R-tree (simplified 2D)
template <std::floating_point T>
class r_tree {
public:
    struct bbox {
        T xmin, ymin, xmax, ymax;

        T area() const { return (xmax - xmin) * (ymax - ymin); }
        T enlargement(const bbox& other) const {
            bbox combined{
                std::min(xmin, other.xmin), std::min(ymin, other.ymin),
                std::max(xmax, other.xmax), std::max(ymax, other.ymax)
            };
            return combined.area() - area();
        }
        bool contains(const bbox& other) const {
            return xmin <= other.xmin && ymin <= other.ymin
                && xmax >= other.xmax && ymax >= other.ymax;
        }
        bool intersects(const bbox& other) const {
            return xmin <= other.xmax && xmax >= other.xmin
                && ymin <= other.ymax && ymax >= other.ymin;
        }
    };

private:
    static constexpr int MAX_ENTRIES = 8;
    static constexpr int MIN_ENTRIES = 3;

    struct entry {
        bbox box;
        int child;    // node index (or -1 for data)
        int data_id;  // data object id
    };

    struct node {
        std::vector<entry> entries;
        bool is_leaf;
    };

    std::vector<node> nodes_;

    bbox compute_bbox(std::span<const entry> entries) const {
        bbox box{std::numeric_limits<T>::max(), std::numeric_limits<T>::max(),
                 -std::numeric_limits<T>::max(), -std::numeric_limits<T>::max()};
        for (const auto& e : entries) {
            box.xmin = std::min(box.xmin, e.box.xmin);
            box.ymin = std::min(box.ymin, e.box.ymin);
            box.xmax = std::max(box.xmax, e.box.xmax);
            box.ymax = std::max(box.ymax, e.box.ymax);
        }
        return box;
    }

    int pick_seed(std::span<const entry> entries) const {
        T worst_waste = -T{1};
        int seed = 0;
        for (size_t i = 0; i < entries.size(); ++i) {
            for (size_t j = i + 1; j < entries.size(); ++j) {
                bbox combined{
                    std::min(entries[i].box.xmin, entries[j].box.xmin),
                    std::min(entries[i].box.ymin, entries[j].box.ymin),
                    std::max(entries[i].box.xmax, entries[j].box.xmax),
                    std::max(entries[i].box.ymax, entries[j].box.ymax)
                };
                T waste = combined.area() - entries[i].box.area() - entries[j].box.area();
                if (waste > worst_waste) {
                    worst_waste = waste;
                    seed = static_cast<int>(i);
                }
            }
        }
        return seed;
    }

public:
    void insert(const bbox& box, int id) {
        if (nodes_.empty()) {
            nodes_.push_back({.entries = {}, .is_leaf = true});
        }

        entry e{.box = box, .child = -1, .data_id = id};
        insert_into(0, e);
    }

    bool insert_into(int node_id, const entry& e) {
        auto& node = nodes_[node_id];

        int best_entry = -1;
        T best_enlargement = std::numeric_limits<T>::max();

        for (int i = 0; i < static_cast<int>(node.entries.size()); ++i) {
            T enlargement = node.entries[i].box.enlargement(e.box);
            if (enlargement < best_enlargement - T{1e-15}) {
                best_enlargement = enlargement;
                best_entry = i;
            } else if (std::abs(enlargement - best_enlargement) < T{1e-15}) {
                if (node.entries[i].box.area() < node.entries[best_entry].box.area())
                    best_entry = i;
            }
        }

        if (node.is_leaf) {
            node.entries.push_back(e);
        } else {
            insert_into(node.entries[best_entry].child, e);
            node.entries[best_entry].box = compute_bbox(
                std::span(nodes_[node.entries[best_entry].child].entries)
            );
        }

        if (static_cast<int>(node.entries.size()) > MAX_ENTRIES) {
            split(node_id);
            return true;
        }
        return false;
    }

    void split(int node_id) {
        auto& node = nodes_[node_id];
        int seed = pick_seed(node.entries);

        std::vector<entry> group1, group2;
        group1.push_back(node.entries[seed]);
        node.entries.erase(node.entries.begin() + seed);

        int seed2 = pick_seed(node.entries);
        group2.push_back(node.entries[seed2]);
        node.entries.erase(node.entries.begin() + seed2);

        // Distribute remaining entries
        while (!node.entries.empty()) {
            bbox bbox1 = compute_bbox(group1);
            bbox bbox2 = compute_bbox(group2);
            // Pick entry with greatest difference in enlargement cost
            int best = 0;
            T best_diff = -T{1};
            for (int i = 0; i < static_cast<int>(node.entries.size()); ++i) {
                T d1 = bbox1.enlargement(node.entries[i].box);
                T d2 = bbox2.enlargement(node.entries[i].box);
                if (std::abs(d1 - d2) > best_diff) {
                    best_diff = std::abs(d1 - d2);
                    best = i;
                }
            }
            T e1 = bbox1.enlargement(node.entries[best].box);
            T e2 = bbox2.enlargement(node.entries[best].box);
            if (e1 < e2) group1.push_back(node.entries[best]);
            else         group2.push_back(node.entries[best]);
            node.entries.erase(node.entries.begin() + best);
        }

        node.entries = group1;
        node new_node{.entries = group2, .is_leaf = node.is_leaf};
        nodes_.push_back(new_node);
    }

    // Range query
    std::vector<int> query(const bbox& query_box) const {
        std::vector<int> results;
        query_recursive(0, query_box, results);
        return results;
    }

    void query_recursive(int node_id, const bbox& query_box,
                         std::vector<int>& results) const {
        const auto& node = nodes_[node_id];
        for (const auto& e : node.entries) {
            if (!e.box.intersects(query_box)) continue;
            if (node.is_leaf) {
                results.push_back(e.data_id);
            } else {
                query_recursive(e.child, query_box, results);
            }
        }
    }
};

// Contour generation via marching squares
template <std::floating_point T>
struct contour_segment {
    point<T, 2> a, b;
};

template <std::floating_point T>
std::vector<contour_segment<T>> marching_squares(
    const std::vector<std::vector<T>>& heights,
    T level,
    T cell_size = T{1}
) {
    int nx = static_cast<int>(heights.size());
    int ny = static_cast<int>(heights[0].size());
    std::vector<contour_segment<T>> contours;

    for (int i = 0; i < nx - 1; ++i) {
        for (int j = 0; j < ny - 1; ++j) {
            // Corner values: upper-left, upper-right, lower-right, lower-left
            T ul = heights[i][j];
            T ur = heights[i + 1][j];
            T lr = heights[i + 1][j + 1];
            T ll = heights[i][j + 1];

            int code = (ul >= level ? 8 : 0)
                     + (ur >= level ? 4 : 0)
                     + (lr >= level ? 2 : 0)
                     + (ll >= level ? 1 : 0);

            if (code == 0 || code == 15) continue;

            T x = T(i) * cell_size, y = T(j) * cell_size;
            auto lerp = [&](T v0, T v1) {
                return (level - v0) / (v1 - v0);
            };

            // Edge midpoints
            point<T, 2> e_top   {x + lerp(ul, ur) * cell_size, y};
            point<T, 2> e_right {x + cell_size, y + lerp(ur, lr) * cell_size};
            point<T, 2> e_bot   {x + lerp(ll, lr) * cell_size, y + cell_size};
            point<T, 2> e_left  {x, y + lerp(ul, ll) * cell_size};

            // Lookup table for segment endpoints (16 cases)
            // Cases 1,2,3,4,5,6,7,8,9,10,11,12,13,14
            switch (code) {
            case 1:  case 14: contours.push_back({e_left,  e_bot});  break;
            case 2:  case 13: contours.push_back({e_bot,   e_right}); break;
            case 3:  case 12: contours.push_back({e_left,  e_right}); break;
            case 4:  case 11: contours.push_back({e_top,   e_right}); break;
            case 5:  case 10: contours.push_back({e_left,  e_top});
                             contours.push_back({e_bot,   e_right}); break;
            case 6:  case 9:  contours.push_back({e_top,   e_bot});   break;
            case 7:  case 8:  contours.push_back({e_left,  e_top});   break;
            }
        }
    }
    return contours;
}

// Compute slope and aspect from DEM
template <std::floating_point T>
struct terrain_attributes {
    T slope;   // radians
    T aspect;  // radians from north
};

template <std::floating_point T>
terrain_attributes<T> compute_terrain(
    const std::vector<std::vector<T>>& heights,
    int i, int j, T cell_size = T{1}
) {
    T dz_dx = (heights[i + 1][j] - heights[i - 1][j]) / (T{2} * cell_size);
    T dz_dy = (heights[i][j + 1] - heights[i][j - 1]) / (T{2} * cell_size);

    T slope = std::atan(std::sqrt(dz_dx * dz_dx + dz_dy * dz_dy));
    T aspect = std::atan2(dz_dy, -dz_dx);
    if (aspect < T{0}) aspect += T{2} * std::numbers::pi_v<T>;

    return {.slope = slope, .aspect = aspect};
}

} // namespace geom
```

## 59.6 Applications

- **Environmental modeling**: watershed delineation, flood simulation
- **Urban planning**: zoning analysis, network routing
- **Navigation**: GPS-based route optimization
- **Climate science**: interpolation of weather station data

## References

1. de Berg, M. et al. *Computational Geometry: Algorithms and Applications*. 3rd ed., Springer, 2008.
2. Samet, H. *Foundations of Multidimensional and Metric Data Structures*. Morgan Kaufmann, 2006.
3. Guttman, A. R-trees: a dynamic index structure for spatial searching. *Proc. SIGMOD*, 47–57, 1984.
4. Beckmann, N. et al. The R*-tree: an efficient and robust access method for points and rectangles. *Proc. SIGMOD*, 322–331, 1990.
