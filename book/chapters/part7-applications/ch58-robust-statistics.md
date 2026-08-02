# Chapter 58: Robust Statistics

## 58.1 Introduction

Robust statistics develops estimators that are insensitive to outliers and deviations from parametric assumptions. Computational geometry provides the algorithmic foundations for depth functions, regression depth, and outlier detection in multivariate data.

## 58.2 Statistical Depth

**Tukey depth** (halfspace depth) measures how central a point $x \in \mathbb{R}^d$ is with respect to a set $P$:

\[
\text{depth}(x, P) = \min_{\|u\|=1} \#\{ p \in P \mid u^T p \ge u^T x \}
\]

It is the minimum number of points in any closed halfspace containing $x$.

### 58.2.1 Depth Contours

The **depth contour** at depth $k$ is the boundary of the set of points with depth $\ge k$. These are nested convex polygons (in $\mathbb{R}^2$) converging to the Tukey median.

## 58.3 Regression Depth

Rousseeuw's **regression depth** measures how "central" a candidate regression hyperplane is. A plane has regression depth $k$ if it must be tilted past $k$ data points before becoming vertical.

## 58.4 M-Estimators

M-estimators minimize a robust loss function $\rho$:

\[
\hat{\theta} = \arg\min_\theta \sum_{i=1}^n \rho(r_i(\theta))
\]

where $r_i$ are residuals. The Huber loss and Tukey's bisquare are common choices.

## 58.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/line>
#include <geom/halfspace>
#include <geom/convex_hull>
#include <vector>
#include <algorithm>
#include <print>
#include <ranges>
#include <random>
#include <map>

namespace geom {

// Tukey depth in 2D — brute force O(n^2 log n) for moderate n
template <std::floating_point T>
class tukey_depth {
    using pt = point<T, 2>;
    std::vector<pt> points_;

public:
    explicit tukey_depth(std::span<const pt> pts)
        : points_(pts.begin(), pts.end()) {}

    // Compute depth of a query point q
    int depth(const pt& q) const {
        int n = static_cast<int>(points_.size());
        if (n < 3) return n;

        int min_depth = n;

        for (int i = 0; i < n; ++i) {
            // Count points on each side of the directed line q -> p_i
            int left = 0, right = 0;
            vec<T, 2> dir = points_[i] - q;
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                T side = cross(dir, points_[j] - q);
                if (side > T{0}) ++left;
                else if (side < T{0}) ++right;
            }
            min_depth = std::min({min_depth, left, right});
            if (min_depth == 0) break;
        }

        return min_depth;
    }

    // Compute depth contour at given depth level
    // Returns the convex polygon of points with depth >= k
    std::optional<polygon<T>> depth_contour(int k) const {
        if (k <= 0) return std::nullopt;

        // Halfspace intersection approach:
        // Points with depth >= k are those inside every halfspace
        // containing >= k points
        std::vector<halfspace<T, 2>> halfspaces;
        int n = static_cast<int>(points_.size());

        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                // The line through p_i, p_j defines two halfspaces
                // We keep the one that contains >= k points
                vec<T, 2> dir = points_[j] - points_[i];
                int cnt_pos = 0, cnt_neg = 0;
                for (const auto& p : points_) {
                    T s = cross(dir, p - points_[i]);
                    if (s > T{0}) ++cnt_pos;
                    else if (s < T{0}) ++cnt_neg;
                }

                if (cnt_pos >= k) {
                    halfspaces.push_back(halfspace<T, 2>{normalize(perp(dir)), points_[i]});
                }
                if (cnt_neg >= k) {
                    halfspaces.push_back(halfspace<T, 2>{normalize(-perp(dir)), points_[i]});
                }
            }
        }

        if (halfspaces.empty()) return std::nullopt;
        return intersect_halfspaces(halfspaces);
    }

    // Tukey median — point with maximum depth
    std::optional<pt> median() const {
        pt best_pt;
        int best_depth = -1;

        // Candidate points: all intersection points of lines through pairs
        // (simplified: just test all data points)
        for (const auto& p : points_) {
            int d = depth(p);
            if (d > best_depth) {
                best_depth = d;
                best_pt = p;
            }
        }
        if (best_depth < 0) return std::nullopt;
        return best_pt;
    }
};

// Regression depth for a line in 2D
template <std::floating_point T>
int regression_depth(
    std::span<const point<T, 2>> data,
    const line<T, 2>& candidate_line
) {
    // Count points that must be crossed when tilting to vertical
    int n = static_cast<int>(data.size());
    std::vector<T> residuals;
    for (const auto& p : data) {
        residuals.push_back(candidate_line.signed_distance(p));
    }
    std::ranges::sort(residuals);

    // Count sign changes from negative to positive
    int depth = 0;
    for (int i = 0; i < n - 1; ++i) {
        if (residuals[i] <= T{0} && residuals[i + 1] > T{0}) {
            depth = std::min(i + 1, n - i - 1);
            break;
        }
    }
    return depth;
}

// Robust line fitting via repeated median
template <std::floating_point T>
line<T, 2> repeated_median_line(std::span<const point<T, 2>> data) {
    int n = static_cast<int>(data.size());
    std::vector<T> slopes;
    for (int i = 0; i < n; ++i) {
        std::vector<T> slopes_i;
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            T dx = data[j].x() - data[i].x();
            if (std::abs(dx) > T{1e-15}) {
                slopes_i.push_back((data[j].y() - data[i].y()) / dx);
            }
        }
        if (!slopes_i.empty()) {
            auto mid = slopes_i.begin() + slopes_i.size() / 2;
            std::nth_element(slopes_i.begin(), mid, slopes_i.end());
            slopes.push_back(*mid);
        }
    }

    auto mid = slopes.begin() + slopes.size() / 2;
    std::nth_element(slopes.begin(), mid, slopes.end());
    T slope = *mid;

    // Median intercept
    std::vector<T> intercepts;
    for (const auto& p : data) {
        intercepts.push_back(p.y() - slope * p.x());
    }
    auto mid2 = intercepts.begin() + intercepts.size() / 2;
    std::nth_element(intercepts.begin(), mid2, intercepts.end());

    return line<T, 2>{slope, *mid2};
}

// Huber M-estimator
template <std::floating_point T>
class huber_m_estimator {
    T k_; // tuning constant

public:
    explicit huber_m_estimator(T k = T{1.345}) : k_(k) {}

    T rho(T r) const {
        if (std::abs(r) <= k_)
            return r * r / T{2};
        else
            return k_ * (std::abs(r) - k_ / T{2});
    }

    T psi(T r) const {
        if (std::abs(r) <= k_)
            return r;
        else
            return k_ * (r >= T{0} ? T{1} : T{-1});
    }

    // Robust regression via iteratively reweighted least squares (IRLS)
    line<T, 2> fit(std::span<const point<T, 2>> data) const {
        int n = static_cast<int>(data.size());
        T sx = T{0}, sy = T{0};
        for (const auto& p : data) {
            sx += p.x(); sy += p.y();
        }
        T mx = sx / T(n), my = sy / T(n);

        // Initial OLS
        T num = T{0}, den = T{0};
        for (const auto& p : data) {
            num += (p.x() - mx) * (p.y() - my);
            den += (p.x() - mx) * (p.x() - mx);
        }
        T slope = den > T{0} ? num / den : T{0};
        T intercept = my - slope * mx;

        // IRLS iterations
        for (int iter = 0; iter < 50; ++iter) {
            T w_num = T{0}, w_den = T{0};
            T w_sum = T{0};

            for (const auto& p : data) {
                T r = p.y() - (slope * p.x() + intercept);
                T w = psi(r) / (r + T{1e-15});
                if (w < T{0}) w = T{0};

                w_num   += w * (p.y() - intercept) * p.x();
                w_den   += w * p.x() * p.x();
                w_sum   += w;
            }

            T new_slope = w_den > T{0} ? w_num / w_den : slope;
            T new_intercept = T{0};
            for (const auto& p : data) {
                T r = p.y() - new_slope * p.x();
                T w = psi(r) / (r + T{1e-15});
                if (w < T{0}) w = T{0};
                new_intercept += w * (p.y() - new_slope * p.x());
            }
            new_intercept /= (w_sum + T{1e-15});

            if (std::abs(new_slope - slope) < T{1e-10} &&
                std::abs(new_intercept - intercept) < T{1e-10})
                break;

            slope = new_slope;
            intercept = new_intercept;
        }

        return line<T, 2>{slope, intercept};
    }
};

} // namespace geom
```

## 58.6 Applications

- **Computer vision**: RANSAC for fundamental matrix estimation
- **Finance**: outlier detection in asset returns
- **Bioinformatics**: robust normalization of microarray data

## References

1. Tukey, J. W. Mathematics and the picturing of data. *Proc. ICM*, 523–531, 1975.
2. Rousseeuw, P. J., Leroy, A. M. *Robust Regression and Outlier Detection*. Wiley, 1987.
3. Rousseeuw, P. J., Hubert, M. Regression depth. *J. American Statistical Association* 94(446):388–402, 1999.
4. Huber, P. J., Ronchetti, E. M. *Robust Statistics*. 2nd ed., Wiley, 2009.
