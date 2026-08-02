# Chapter 54: Pattern Recognition

## 54.1 Introduction

Pattern recognition uses geometric and statistical methods to classify, cluster, and identify structure in data. Computational geometry contributes nearest-neighbor search, clustering, dimensionality reduction, and shape matching.

## 54.2 Nearest-Neighbor Search

Given a set of points $P \subset \mathbb{R}^d$, the $k$-nearest neighbor ($k$-NN) classifier labels a query point by majority vote among its $k$ closest neighbors. Efficient search uses $k$d-trees, cover trees, or locality-sensitive hashing (LSH).

### 54.2.1 $k$d-Tree

A $k$d-tree recursively partitions space by axis-aligned hyperplanes at the median coordinate. Nearest-neighbor search prunes subtrees whose bounding box is farther than the current best.

## 54.3 Clustering

**$k$-means** clustering partitions $n$ points into $k$ clusters minimizing the sum of squared distances to cluster centers. The geometric structure is the **Voronoi diagram** of the centers.

## 54.4 Dimensionality Reduction

**Principal Component Analysis** (PCA) computes the orthogonal projection onto the top $k$ eigenvectors of the covariance matrix, capturing maximum variance.

## 54.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/vector>
#include <algorithm>
#include <vector>
#include <queue>
#include <print>
#include <ranges>
#include <cmath>
#include <numeric>

namespace geom {

// kd-tree for nearest neighbor
template <std::floating_point T, int D>
class kd_tree {
    using pt = point<T, D>;

    struct node {
        pt    point_;
        int   idx_;
        int   left_, right_;
        int   axis_;
    };

    std::vector<node> nodes_;

    int build(std::vector<std::pair<pt, int>>& pts, int depth) {
        if (pts.empty()) return -1;

        int axis = depth % D;
        auto mid = pts.begin() + pts.size() / 2;
        std::nth_element(pts.begin(), mid, pts.end(),
            [axis](const auto& a, const auto& b) {
                return a.first[axis] < b.first[axis];
            });

        int idx = static_cast<int>(nodes_.size());
        nodes_.push_back({pts[mid->first], mid->second, -1, -1, axis});

        std::vector<std::pair<pt, int>> left_pts(pts.begin(), mid);
        std::vector<std::pair<pt, int>> right_pts(mid + 1, pts.end());

        nodes_[idx].left_ = build(left_pts, depth + 1);
        nodes_[idx].right_ = build(right_pts, depth + 1);
        return idx;
    }

    void nearest(int node_idx, const pt& query, int& best_idx, T& best_dist) const {
        if (node_idx < 0) return;
        const auto& n = nodes_[node_idx];

        T d = distance_squared(query, n.point_);
        if (d < best_dist) {
            best_dist = d;
            best_idx = n.idx_;
        }

        T diff = query[n.axis_] - n.point_[n.axis_];
        int near = (diff <= T{0}) ? n.left_ : n.right_;
        int far  = (diff <= T{0}) ? n.right_ : n.left_;

        nearest(near, query, best_idx, best_dist);
        if (diff * diff < best_dist) {
            nearest(far, query, best_idx, best_dist);
        }
    }

    void k_nearest(int node_idx, const pt& query, int k,
                   std::priority_queue<std::pair<T, int>>& pq) const {
        if (node_idx < 0) return;
        const auto& n = nodes_[node_idx];

        T d = distance_squared(query, n.point_);
        if (static_cast<int>(pq.size()) < k) {
            pq.push({d, n.idx_});
        } else if (d < pq.top().first) {
            pq.pop();
            pq.push({d, n.idx_});
        }

        T diff = query[n.axis_] - n.point_[n.axis_];
        int near = (diff <= T{0}) ? n.left_ : n.right_;
        int far  = (diff <= T{0}) ? n.right_ : n.left_;

        k_nearest(near, query, k, pq);

        T threshold = static_cast<int>(pq.size()) < k
            ? std::numeric_limits<T>::max()
            : pq.top().first;
        if (diff * diff < threshold) {
            k_nearest(far, query, k, pq);
        }
    }

public:
    explicit kd_tree(std::span<const pt> points) {
        std::vector<std::pair<pt, int>> pts;
        for (int i = 0; i < static_cast<int>(points.size()); ++i)
            pts.push_back({points[i], i});
        build(pts, 0);
    }

    int nearest_neighbor(const pt& query) const {
        int best_idx = -1;
        T best_dist = std::numeric_limits<T>::max();
        nearest(0, query, best_idx, best_dist);
        return best_idx;
    }

    std::vector<int> k_nearest_neighbors(const pt& query, int k) const {
        std::priority_queue<std::pair<T, int>> pq;
        k_nearest(0, query, k, pq);

        std::vector<int> result;
        while (!pq.empty()) {
            result.push_back(pq.top().second);
            pq.pop();
        }
        std::ranges::reverse(result);
        return result;
    }
};

// PCA (unsupervised)
template <std::floating_point T, int D>
struct pca_result {
    point<T, D>  mean;
    matrix<T, D, D> eigenvectors;
    std::array<T, D> eigenvalues;
};

template <std::floating_point T, int D>
pca_result<T, D> pca(std::span<const point<T, D>> data) {
    // Compute mean
    point<T, D> mean{};
    for (const auto& p : data) mean += p;
    mean /= static_cast<T>(data.size());

    // Covariance matrix
    matrix<T, D, D> cov{};
    for (const auto& p : data) {
        auto centered = p - mean;
        for (int i = 0; i < D; ++i)
            for (int j = 0; j < D; ++j)
                cov[i][j] += centered[i] * centered[j];
    }
    for (auto& v : cov)
        v /= static_cast<T>(data.size());

    // Power iteration for top eigenvalue (simplified — eigen decomposition)
    auto [eigvecs, eigvals] = symmetric_eigen_decompose(cov);

    return {.mean = mean, .eigenvectors = eigvecs, .eigenvalues = eigvals};
}

// k-means clustering
template <std::floating_point T, int D>
class k_means {
    using pt = point<T, D>;
    std::vector<pt> centers_;
    std::vector<int> assignments_;

public:
    k_means(std::span<const pt> data, int k, int max_iter = 100) {
        // Initialize with k-means++
        std::mt19937 rng{42};
        std::vector<pt> points(data.begin(), data.end());

        centers_.push_back(points[std::uniform_int_distribution<int>(0, points.size()-1)(rng)]);
        for (int c = 1; c < k; ++c) {
            std::vector<T> min_dists;
            for (const auto& p : points) {
                T d = std::numeric_limits<T>::max();
                for (const auto& center : centers_) {
                    d = std::min(d, distance_squared(p, center));
                }
                min_dists.push_back(d);
            }
            std::discrete_distribution<int> dist(min_dists.begin(), min_dists.end());
            centers_.push_back(points[dist(rng)]);
        }

        // Lloyd iterations
        assignments_.resize(data.size());
        for (int iter = 0; iter < max_iter; ++iter) {
            // Assign
            bool changed = false;
            for (size_t i = 0; i < data.size(); ++i) {
                int best = 0;
                T best_d = distance_squared(data[i], centers_[0]);
                for (int j = 1; j < k; ++j) {
                    T d = distance_squared(data[i], centers_[j]);
                    if (d < best_d) { best = j; best_d = d; }
                }
                if (assignments_[i] != best) {
                    assignments_[i] = best;
                    changed = true;
                }
            }
            if (!changed) break;

            // Update centers
            std::vector<pt> new_centers(k);
            std::vector<int> counts(k, 0);
            for (size_t i = 0; i < data.size(); ++i) {
                new_centers[assignments_[i]] += data[i];
                counts[assignments_[i]]++;
            }
            for (int j = 0; j < k; ++j) {
                if (counts[j] > 0)
                    centers_[j] = new_centers[j] / T(counts[j]);
            }
        }
    }

    std::span<const pt> centers() const { return centers_; }
    std::span<const int> assignments() const { return assignments_; }
};

// k-NN classifier
template <std::floating_point T, int D>
int knn_classify(
    std::span<const point<T, D>> train_data,
    std::span<const int> train_labels,
    const point<T, D>& query,
    int k
) {
    kd_tree<T, D> tree(train_data);
    auto neighbors = tree.k_nearest_neighbors(query, k);

    std::map<int, int> votes;
    for (int idx : neighbors)
        votes[train_labels[idx]]++;
    return std::ranges::max_element(votes, {},
        [](const auto& p) { return p.second; })->first;
}

} // namespace geom
```

## 54.6 Applications

- **Image classification**: feature-based object recognition
- **Anomaly detection**: distance-based outlier detection
- **Document clustering**: geometric embedding of text

## References

1. Duda, R. O., Hart, P. E., Stork, D. G. *Pattern Classification*. 2nd ed., Wiley, 2001.
2. Bishop, C. M. *Pattern Recognition and Machine Learning*. Springer, 2006.
3. Friedman, J. H., Bentley, J. L., Finkel, R. A. An algorithm for finding best matches in logarithmic expected time. *ACM Trans. Math. Software* 3(3):209–226, 1977.
4. Arthur, D., Vassilvitskii, S. k-means++: the advantages of careful seeding. *Proc. SODA*, 1027–1035, 2007.
