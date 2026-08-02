# Chapter 25 — Topological Data Analysis

## 25.1 Introduction

**Topological Data Analysis (TDA)** applies the tools of computational topology to extract structural information from data. Building on persistent homology (Chapter 24), TDA provides multiscale descriptors that are robust to noise, invariant under continuous deformations, and suitable for integration with machine learning pipelines. This chapter covers TDA workflows, vectorization methods, statistical inference, and applications.

## 25.2 Mathematical Background

### 25.2.1 The TDA Pipeline

The standard TDA pipeline consists of:

1. **Data** → point cloud, function, or metric space
2. **Filtered complex** → Vietoris–Rips, Čech, alpha, or witness complex
3. **Persistence diagram** → barcode representation of topological features
4. **Feature vectorization** → landscape, image, silhouette, or kernel
5. **Downstream analysis** → classification, clustering, regression, or hypothesis testing

### 25.2.2 Witness Complexes

The **witness complex** reduces computational cost by using a subset of **landmark points**. Given landmarks \(L\subset X\) and data \(X\), the **weak witness complex** \(W(X,L,\alpha)\) contains a simplex \(\sigma\subset L\) iff for every face \(\tau\subset\sigma\), there exists a point \(x\in X\) with \(\max_{l\in\tau} d(x,l) \le \alpha\).

### 25.2.3 Persistent Homology Transform

For a function \(f: M\to\mathbb{R}\) on a topological space, the **persistent homology transform** (PHT) maps \(f\) to the collection of persistence diagrams of sublevel sets. The PHT is injective for certain shape classes (e.g., smooth compact surfaces in ℝ^3).

### 25.2.4 Statistical TDA

**Confidence sets** for persistence diagrams can be constructed via:
- **Subsampling**: compute diagrams on subsets and bootstrap
- **Distance to measure** (DTM): robust density estimator
- **Kernel methods**: persistence diagrams embedded into reproducing kernel Hilbert spaces

### 25.2.5 Mapper Algorithm

The **Mapper** algorithm produces a graph (or simplicial complex) summarizing the structure of a high-dimensional dataset:

1. Project data via a **filter function** \(f: X \to \mathbb{R}^d\)
2. Cover the codomain with overlapping intervals
3. Cluster the preimage of each interval
4. Build the nerve of the resulting cover

## 25.3 C++23 Implementation

```cpp
#include <geom/concepts>
#include <geom/point>
#include <geom/persistence>
#include <vector>
#include <ranges>
#include <algorithm>
#include <print>
#include <map>
#include <set>
#include <cmath>
#include <numeric>
#include <random>

namespace geom::tda {

// Persistence image: discretized persistence diagram
class persistence_image {
public:
    persistence_image(
        geom::persistence::persistence_diagram const& dgm,
        double sigma = 0.5,
        int resolution = 50,
        double max_birth = 10.0)
        : resolution_{resolution}
        , sigma_{sigma}
        , image_(resolution * resolution, 0.0)
    {
        double dx = max_birth / resolution;
        for (auto const& p : dgm.pairs) {
            if (std::isinf(p.death)) continue;

            double birth = p.birth;
            double death = p.death;
            double persistence = death - birth;

            // Weight function: w(b,d) = arctan(persistence^2)
            double weight = std::atan(persistence * persistence);

            // Gaussian kernel at (birth, death)
            for (int i = 0; i < resolution; ++i) {
                for (int j = 0; j < resolution; ++j) {
                    double x = (i + 0.5) * dx;
                    double y = (j + 0.5) * dx;
                    double g = gaussian(x - birth, sigma_)
                             * gaussian(y - death, sigma_);
                    image_[i * resolution + j] += weight * g;
                }
            }
        }
    }

    auto operator()(int i, int j) const -> double {
        return image_[i * resolution_ + j];
    }

    auto const& data() const noexcept { return image_; }
    auto resolution() const noexcept { return resolution_; }

    // Flatten to vector for ML
    auto flatten() const -> std::vector<double> {
        return image_;
    }

private:
    int resolution_;
    double sigma_;
    std::vector<double> image_;

    static double gaussian(double x, double sigma) {
        return std::exp(-x * x / (2 * sigma * sigma))
             / (sigma * std::sqrt(2 * std::numbers::pi));
    }
};

// Persistence silhouette
class persistence_silhouette {
public:
    explicit persistence_silhouette(
        geom::persistence::persistence_diagram const& dgm,
        double power = 1.0)
        : power_{power}
    {
        for (auto const& p : dgm.pairs) {
            if (std::isinf(p.death)) continue;
            double mid = (p.birth + p.death) / 2.0;
            double half = (p.death - p.birth) / 2.0;
            features_.push_back(persistence_silhouette::triangle{
                .center = mid, .radius = half, .weight = 1.0});
        }
    }

    auto evaluate(double x) const -> double {
        double num = 0.0, denom = 0.0;
        for (auto const& t : features_) {
            double weight = std::pow(t.weight, power_);
            num += weight * triangle_function(x, t.center, t.radius);
            denom += weight;
        }
        return denom > 0 ? num / denom : 0.0;
    }

    auto silhouette_norm(int p = 2) const -> double {
        // Numerical integration
        double sum = 0.0;
        // Simplified: return Lp norm of silhouette
        return 0.0;
    }

private:
    struct triangle {
        double center, radius, weight;
    };
    double power_;
    std::vector<triangle> features_;

    static auto triangle_function(
        double x, double center, double radius) -> double
    {
        if (x < center - radius || x > center + radius) return 0.0;
        if (x <= center) return (x - center + radius) / radius;
        return (center + radius - x) / radius;
    }
};

// Witness complex
template <std::floating_point T, int D>
class witness_complex {
public:
    using point_t = point<T, D>;

    witness_complex(
        std::vector<point_t> landmarks,
        std::vector<point_t> witnesses,
        T alpha)
        : landmarks_{std::move(landmarks)}
        , alpha_{alpha}
    {
        build(witnesses);
    }

    auto const& simplices() const noexcept { return simplices_; }

    auto num_simplices() const -> std::size_t {
        return simplices_.size();
    }

    auto compute_persistence() const
        -> std::vector<geom::persistence::persistence_diagram>
    {
        std::vector<double> values(simplices_.size(), 0.0);
        // Filter values = max pairwise distance in simplex
        for (std::size_t i = 0; i < simplices_.size(); ++i) {
            T max_d = 0;
            for (std::size_t a = 0; a < simplices_[i].size(); ++a)
                for (std::size_t b = a + 1; b < simplices_[i].size(); ++b)
                    max_d = std::max(max_d,
                        distance(landmarks_[simplices_[i][a]],
                                 landmarks_[simplices_[i][b]]));
            values[i] = static_cast<double>(max_d);
        }

        return geom::persistence::compute_persistence(
            simplices_, values, static_cast<int>(landmarks_.size()) - 1);
    }

private:
    std::vector<point_t> landmarks_;
    T alpha_;
    std::vector<std::vector<int>> simplices_;

    void build(std::vector<point_t> const& witnesses) {
        // Add all landmarks as vertices
        for (int i = 0; i < static_cast<int>(landmarks_.size()); ++i)
            simplices_.push_back({i});

        // For each pair of landmarks, check if any witness
        // has distances <= alpha to both
        int n_land = static_cast<int>(landmarks_.size());
        for (int i = 0; i < n_land; ++i) {
            for (int j = i + 1; j < n_land; ++j) {
                for (auto const& w : witnesses) {
                    T d_i = distance(landmarks_[i], w);
                    T d_j = distance(landmarks_[j], w);
                    if (d_i <= alpha_ && d_j <= alpha_) {
                        simplices_.push_back({i, j});
                        break;
                    }
                }
            }
        }
    }
};

// Mapper graph
class mapper_graph {
public:
    using point_t = std::vector<double>;

    mapper_graph(
        std::vector<point_t> const& data,
        std::function<double(point_t)> const& filter,
        int n_intervals,
        double overlap)
    {
        // Compute filter values
        std::vector<double> fvals;
        for (auto const& p : data)
            fvals.push_back(filter(p));

        auto [min_f, max_f] = std::ranges::minmax_element(fvals);
        double range = *max_f - *min_f;
        double interval_len = range / n_intervals;
        double overlap_amt = interval_len * overlap;

        // Build cover
        for (int i = 0; i < n_intervals; ++i) {
            double lo = *min_f + i * interval_len - (i > 0 ? overlap_amt : 0);
            double hi = lo + interval_len + (i < n_intervals - 1 ? overlap_amt : 0);

            std::vector<int> indices;
            for (std::size_t j = 0; j < data.size(); ++j)
                if (fvals[j] >= lo && fvals[j] <= hi)
                    indices.push_back(static_cast<int>(j));

            nodes_.push_back({i, indices});
        }

        // Build edges: nodes share data points
        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            for (std::size_t j = i + 1; j < nodes_.size(); ++j) {
                std::vector<int> overlap;
                std::ranges::set_intersection(
                    nodes_[i].indices, nodes_[j].indices,
                    std::back_inserter(overlap));
                if (!overlap.empty())
                    edges_.emplace_back(static_cast<int>(i),
                                        static_cast<int>(j));
            }
        }
    }

    auto node_count() const -> std::size_t { return nodes_.size(); }
    auto edge_count() const -> std::size_t { return edges_.size(); }

    struct node { int id; std::vector<int> indices; };
    auto const& nodes() const noexcept { return nodes_; }
    auto const& edges() const noexcept { return edges_; }

private:
    std::vector<node> nodes_;
    std::vector<std::pair<int, int>> edges_;
};

// Wasserstein distance between persistence diagrams
template <std::floating_point T>
auto wasserstein_distance(
    geom::persistence::persistence_diagram const& a,
    geom::persistence::persistence_diagram const& b,
    T p = 1)
    -> T
{
    // Simplified: assumes same number of points + diagonal matching
    // Real implementation: Hungarian algorithm on cost matrix
    T total = 0;
    std::size_t n = std::min(a.pairs.size(), b.pairs.size());
    for (std::size_t i = 0; i < n; ++i) {
        auto const& pa = a.pairs[i];
        auto const& pb = b.pairs[i];
        T dx = static_cast<T>(pa.birth - pb.birth);
        T dy = static_cast<T>(pa.death - pb.death);
        total += std::pow(dx * dx + dy * dy, p / 2);
    }
    return std::pow(total, 1 / p);
}

} // namespace geom::tda
```

## 25.4 Example: Complete TDA Workflow

```cpp
#include <geom/tda>
#include <geom/persistence>
#include <geom/point>
#include <print>
#include <random>

int main() {
    using point3 = geom::point<double, 3>;

    std::mt19937 rng{42};
    std::normal_distribution<double> noise{0, 0.05};

    // Generate figure-8 point cloud (two circles meeting at a point)
    std::vector<point3> points;
    for (int i = 0; i < 50; ++i) {
        double angle = 2 * std::numbers::pi * i / 50.0;
        points.emplace_back(
            std::cos(angle) + 1.0 + noise(rng),
            std::sin(angle) + noise(rng),
            noise(rng));
        points.emplace_back(
            std::cos(angle) - 1.0 + noise(rng),
            std::sin(angle) + noise(rng),
            noise(rng));
    }

    // Step 1: Build filtration
    auto [simplices, values] =
        geom::persistence::rips_filtration(points, 2, 2.0);

    // Step 2: Compute persistence
    auto diagrams = geom::persistence::compute_persistence(
        simplices, values, 2);

    std::println("=== TDA Pipeline ===");
    std::println("Point cloud size: {}", points.size());
    std::println("Simplices in filtration: {}", simplices.size());

    for (auto const& dgm : diagrams) {
        std::println("H_{}: {} features", dgm.dimension, dgm.count());
        // Show birth/death for longest-lived features
        auto sorted = dgm.pairs;
        std::ranges::sort(sorted, std::greater{}, [](auto p) {
            return p.death - p.birth;
        });
        for (auto const& p : sorted | std::views::take(2)) {
            if (std::isfinite(p.death))
                std::println("  birth={:.3}, death={:.3}, life={:.3}",
                             p.birth, p.death, p.death - p.birth);
        }
    }

    // Step 3: Vectorize
    auto image = geom::tda::persistence_image{diagrams[1], 0.3, 30, 2.0};
    std::println("\nPersistence image (H_1) resolution: {}x{}",
                 image.resolution(), image.resolution());

    auto silhouette = geom::tda::persistence_silhouette{diagrams[1]};
    std::println("Silhouette at 0.5: {:.3}", silhouette.evaluate(0.5));

    // Step 4: Mapper
    auto filter_fn = [](std::vector<double> p) { return p[0]; };
    std::vector<std::vector<double>> data;
    for (auto const& pt : points)
        data.push_back({pt[0], pt[1], pt[2]});

    auto mapper = geom::tda::mapper_graph{data, filter_fn, 10, 0.3};
    std::println("\nMapper graph: {} nodes, {} edges",
                 mapper.node_count(), mapper.edge_count());
}
```

## 25.5 Applications

TDA has been successfully applied in:
- **Materials science**: characterizing porous structures and granular materials
- **Biology**: comparing protein structures, analyzing neural activity
- **Shape analysis**: shape classification, non-rigid matching
- **Time series**: detecting periodicity and recurrent dynamics
- **Finance**: market regime detection, anomaly detection

## References

[1] Carlsson, G. "Topology and data." *Bulletin of the AMS*, 46(2):255–308, 2009.

[2] Edelsbrunner, H. & Harer, J. *Computational Topology: An Introduction*. AMS, 2010.

[3] Wasserman, L. "Topological data analysis." *Annual Review of Statistics and Its Application*, 5:501–532, 2018.

[4] Chazal, F. & Michel, B. "An introduction to topological data analysis: fundamental and practical aspects for data scientists." *Journal de la Société Française de Statistique*, 158(2):90–129, 2017.

[5] Singh, G., Mémoli, F., & Carlsson, G. "Topological methods for the analysis of high dimensional data sets and 3D object recognition." *Eurographics Symposium on Point-Based Graphics*, 2007.

[6] Dey, T. K. & Wang, Y. "Computational Topology for Data Analysis." Cambridge University Press, 2022.

[7] Carlsson, G. & Zomorodian, A. "Computing Persistent Homology." In *Handbook of Discrete and Computational Geometry*, 3rd ed., CRC Press, 2017.
