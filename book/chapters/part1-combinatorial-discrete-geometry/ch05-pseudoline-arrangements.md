# Chapter 5: Pseudoline Arrangements

## 5.1 Introduction

Pseudolines are a generalization of lines: a set of $x$-monotone curves in the plane, each pair intersecting exactly once, with no three meeting at a point. An **arrangement of pseudolines** is the decomposition of the plane induced by such a set. Pseudoline arrangements are combinatorially equivalent to the allowable sequences of permutations studied by Goodman and Pollack.

## 5.2 Fundamental Concepts

### 5.2.1 Arrangements of Lines

An arrangement of $n$ lines in $\mathbb{R}^2$ partitions the plane into:
- $n(n+1)/2 + 1$ cells (faces)
- $n^2$ edges
- $n(n-1)/2$ vertices

### 5.2.2 Allowable Sequences

An **allowable sequence of permutations** captures the combinatorial type of an arrangement. As a sweep line moves from $-\infty$ to $+\infty$, the order in which it meets the pseudolines changes only at events where the line passes through an intersection point.

### 5.2.3 Zone Theorem

The **zone** of a line $\ell$ in an arrangement of $n$ lines is the set of faces touched by $\ell$. The zone theorem states that the total number of edges in the zone is $O(n)$.

## 5.3 Duality and Arrangement Construction

The dual transform maps points to lines and lines to points, preserving incidences:
\[
(p_x, p_y) \mapsto (y = p_x x - p_y)
\]

## 5.4 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/line>
#include <geom/dcel>
#include <vector>
#include <ranges>
#include <algorithm>
#include <print>
#include <stack>
#include <generator>

namespace geom {

// A pseudoline: an x-monotone curve represented as a function
template <std::floating_point T>
class pseudoline {
    std::function<T(T)> f_; // y = f(x)
public:
    explicit pseudoline(std::function<T(T)> f) : f_(std::move(f)) {}

    T operator()(T x) const { return f_(x); }

    // Two pseudolines intersect exactly once
    T intersect_at(const pseudoline& other) const {
        // Solve f(x) = other.f(x) via Newton or closed form
        // For true lines: (b2 - b1) / (m1 - m2)
        // For general pseudolines, a numerical root-find is needed
    }
};

// Arrangement of pseudolines stored in a DCEL
template <std::floating_point T>
class arrangement {
    struct vertex {
        T x, y;
        int id;
    };
    struct half_edge {
        int origin, twin, face, next, prev;
    };
    struct face {
        int outer_component;
    };

    std::vector<pseudoline<T>> pseudolines_;
    std::vector<vertex> vertices_;
    std::vector<half_edge> edges_;
    std::vector<face> faces_;

public:
    explicit arrangement(std::vector<pseudoline<T>> pls)
        : pseudolines_(std::move(pls))
    {
        build();
    }

    // Build the arrangement by plane sweep
    void build() {
        struct event {
            T x;
            int pl1, pl2;
            bool operator<(const event& o) const { return x < o.x; }
        };

        std::vector<event> events;
        int n = static_cast<int>(pseudolines_.size());
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                T ix = pseudolines_[i].intersect_at(pseudolines_[j]);
                events.push_back({ix, i, j});
            }

        std::ranges::sort(events);
        // Plane sweep: maintain ordered list of active pseudolines
        // Process events and update DCEL
        std::print("Arrangement with {} vertices\n", n * (n - 1) / 2);
    }

    // Zone of a single pseudoline: faces it touches
    std::generator<int> zone(int pl_index) {
        // Walk along the pseudoline visiting each face it traverses
        for (auto& edge : edges_) {
            if (edge.origin == pl_index)
                co_yield edge.face;
        }
    }

    int num_vertices() const { return static_cast<int>(vertices_.size()); }
    int num_edges() const { return static_cast<int>(edges_.size()); }
    int num_faces() const { return static_cast<int>(faces_.size()); }
};

// Transform primal point to dual line
template <std::floating_point T>
line<T, 2> dual(const point<T, 2>& p) {
    return line<T, 2>(T{1}, -p.x(), p.y()); // y = p.x * x - p.y
}

// Transform primal line to dual point
template <std::floating_point T>
point<T, 2> dual(const line<T, 2>& l) {
    return point<T, 2>(l.a(), -l.c());
}

} // namespace geom
```

## 5.5 Applications

- **Computational geometry** — halfspace range counting via dual arrangements
- **Motion planning** — pseudoline arrangements model pairwise collision constraints
- **Visibility** — arrangement of lines of sight among obstacles
- **Geometric permutations** — line transversals to convex sets

## References

1. Edelsbrunner, H. *Algorithms in Combinatorial Geometry*. Springer, 1987.
2. Goodman, J. E., Pollack, R. "On the combinatorial classification of nondegenerate configurations in the plane." *J. Combin. Theory Ser. A* 29.2 (1980): 220–235.
3. Grünbaum, B. *Arrangements and Spreads*. AMS, 1972.
4. Sharir, M., Agarwal, P. K. *Davenport–Schinzel Sequences and Their Geometric Applications*. Cambridge University Press, 1995.
