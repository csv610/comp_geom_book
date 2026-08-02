# Chapter 66: Genomic Data

## 66.1 Introduction

Genomics generates vast quantities of sequence and spatial data. Computational geometry provides tools for genome assembly, comparative genomics, phylogenetics, and spatial analysis of chromosome conformation.

## 66.2 Genome Mapping and Assembly

**Genome assembly** reconstructs a genome from short sequencing reads. The problem maps to graph problems in the **de Bruijn graph** — a directed graph over $k$-mers where edges represent $(k+1)$-mer overlaps. Traversing an Eulerian path through the graph reconstructs the sequence.

### 66.2.1 Optical Mapping

Optical mapping generates ordered restriction maps of single DNA molecules. Aligning these maps is a geometric problem: given a sequence of fragment lengths, find the best match to a reference.

## 66.3 Phylogenetic Trees

A **phylogenetic tree** represents evolutionary relationships among species. The **neighbor-joining** algorithm builds a tree from a distance matrix by iteratively merging the closest pair of taxa.

## 66.4 Chromosome Conformation

Hi-C data measures the frequency of spatial contacts between genomic loci. The resulting contact matrix $M_{ij}$ (number of contacts between locus $i$ and locus $j$) is used to infer the 3D organization of the genome.

## 66.5 C++23 Implementation

```cpp
#include <geom/config>
#include <geom/point>
#include <geom/matrix>
#include <geom/tree>
#include <vector>
#include <array>
#include <print>
#include <optional>
#include <ranges>
#include <map>
#include <set>
#include <queue>
#include <numeric>

namespace geom {

// de Bruijn graph for genome assembly
template <std::floating_point T>
class de_bruijn_graph {
    int k_;  // k-mer size
    std::map<std::string, int> node_ids_;
    std::vector<std::string> kmers_;
    std::vector<std::vector<int>> out_edges_;
    std::vector<int> in_degree_;
    std::vector<int> out_degree_;

public:
    explicit de_bruijn_graph(int k) : k_(k) {}

    void add_read(std::string_view read) {
        if (read.size() < static_cast<size_t>(k_ + 1)) return;

        for (size_t i = 0; i <= read.size() - k_ - 1; ++i) {
            std::string left_kmer(read.substr(i, k_));
            std::string right_kmer(read.substr(i + 1, k_));

            if (!node_ids_.contains(left_kmer)) {
                node_ids_[left_kmer] = static_cast<int>(kmers_.size());
                kmers_.push_back(left_kmer);
                out_edges_.emplace_back();
                in_degree_.push_back(0);
                out_degree_.push_back(0);
            }
            if (!node_ids_.contains(right_kmer)) {
                node_ids_[right_kmer] = static_cast<int>(kmers_.size());
                kmers_.push_back(right_kmer);
                out_edges_.emplace_back();
                in_degree_.push_back(0);
                out_degree_.push_back(0);
            }

            int u = node_ids_[left_kmer];
            int v = node_ids_[right_kmer];
            out_edges_[u].push_back(v);
            ++out_degree_[u];
            ++in_degree_[v];
        }
    }

    // Find Eulerian path (simplified: assumes graph is balanced)
    std::string assemble() const {
        if (kmers_.empty()) return {};

        // Find start node (out > in), or any node
        int start = 0;
        for (int i = 0; i < static_cast<int>(kmers_.size()); ++i) {
            if (out_degree_[i] > in_degree_[i]) {
                start = i;
                break;
            }
        }

        // Hierholzer's algorithm
        std::vector<int> path;
        std::vector<int> stack = {start};
        std::vector<std::vector<int>> adj = out_edges_;

        while (!stack.empty()) {
            int v = stack.back();
            if (!adj[v].empty()) {
                int u = adj[v].back();
                adj[v].pop_back();
                stack.push_back(u);
            } else {
                path.push_back(v);
                stack.pop_back();
            }
        }

        if (path.size() != kmers_.size() + 1) return {};

        // Build sequence
        std::string result = kmers_[path.back()];
        path.pop_back();
        for (auto it = path.rbegin(); it != path.rend(); ++it) {
            result.push_back(kmers_[*it].back());
        }
        return result;
    }
};

// Neighbor-joining phylogenetic tree
template <std::floating_point T>
class neighbor_joining {
    // Distance matrix
    std::vector<std::vector<T>> dist_;
    int n_;

    struct tree_node {
        int id;
        int left, right;
        T left_dist, right_dist;
        bool is_leaf;
    };

public:
    explicit neighbor_joining(std::span<const std::vector<T>> dist_matrix)
        : dist_(dist_matrix.begin(), dist_matrix.end()),
          n_(static_cast<int>(dist_matrix.size())) {}

    // Build the tree
    std::vector<tree_node> build() {
        int n = n_;
        std::vector<std::vector<T>> D = dist_;
        std::vector<tree_node> nodes;
        std::vector<int> active(n);
        std::ranges::iota(active, 0);

        // Track clusters
        std::vector<std::vector<int>> clusters(n);
        for (int i = 0; i < n; ++i) clusters[i] = {i};

        while (n > 2) {
            // Compute Q matrix
            std::vector<T> row_sum(n, T{0});
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    row_sum[i] += D[i][j];

            T min_q = std::numeric_limits<T>::max();
            int mini = 0, minj = 1;

            for (int i = 0; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    T q = (n - 2) * D[i][j] - row_sum[i] - row_sum[j];
                    if (q < min_q) {
                        min_q = q;
                        mini = i; minj = j;
                    }
                }
            }

            // Distance to new node
            T dij = D[mini][minj];
            T diu = dij / T{2} + (row_sum[mini] - row_sum[minj]) / (T{2} * T(n - 2));
            T dju = dij - diu;

            // Create new node
            int new_id = static_cast<int>(nodes.size());
            nodes.push_back({
                .id = new_id,
                .left = active[mini], .right = active[minj],
                .left_dist = diu, .right_dist = dju,
                .is_leaf = false
            });

            // Compute distances from new node to all others
            std::vector<T> new_dist(n + 1, T{0});
            for (int k = 0; k < n; ++k) {
                if (k != mini && k != minj) {
                    new_dist[k] = (D[mini][k] + D[minj][k] - dij) / T{2};
                }
            }
            new_dist[mini] = new_dist[minj] = T{0};

            // Merge mini, minj into new node
            std::vector<std::vector<T>> D_new(n - 1, std::vector<T>(n - 1));
            int idx = 0;
            for (int i = 0; i < n; ++i) {
                if (i == mini || i == minj) continue;
                int jdx = 0;
                for (int j = 0; j < n; ++j) {
                    if (j == mini || j == minj) continue;
                    D_new[idx][jdx] = D[i][j];
                    ++jdx;
                }
                D_new[idx][n - 2] = new_dist[i];
                D_new[n - 2][idx] = new_dist[i];
                ++idx;
            }

            D = std::move(D_new);
            std::vector<int> new_active;
            for (int i = 0; i < n; ++i) {
                if (i != mini && i != minj)
                    new_active.push_back(active[i]);
            }
            new_active.push_back(new_id);
            active = std::move(new_active);
            --n;
        }

        // Last join
        int new_id = static_cast<int>(nodes.size());
        nodes.push_back({
            .id = new_id,
            .left = active[0], .right = active[1],
            .left_dist = D[0][1] / T{2},
            .right_dist = D[0][1] / T{2},
            .is_leaf = false
        });

        return nodes;
    }
};

// Hi-C data analysis: 3D genome reconstruction from contact matrix
template <std::floating_point T>
class hic_reconstruction {
    std::vector<std::vector<T>> contact_matrix_;
    int n_loci_;

public:
    hic_reconstruction(std::span<const std::vector<T>> matrix)
        : contact_matrix_(matrix.begin(), matrix.end()),
          n_loci_(static_cast<int>(matrix.size())) {}

    // Metric MDS reconstruction of 3D positions
    std::vector<point<T, 3>> reconstruct_3d(int dim = 3) const {
        // Convert contacts to distances: d_ij = 1 / c_ij (with normalization)
        std::vector<std::vector<T>> D(n_loci_, std::vector<T>(n_loci_));
        for (int i = 0; i < n_loci_; ++i) {
            for (int j = 0; j < n_loci_; ++j) {
                if (i == j) {
                    D[i][j] = T{0};
                } else {
                    T c = std::max(contact_matrix_[i][j], T{1e-10});
                    D[i][j] = T{1} / std::sqrt(c);
                }
            }
        }

        // Double-centering
        std::vector<T> row_mean(n_loci_), col_mean(n_loci_);
        T grand_mean = T{0};
        for (int i = 0; i < n_loci_; ++i) {
            for (int j = 0; j < n_loci_; ++j) {
                T d2 = D[i][j] * D[i][j];
                row_mean[i] += d2;
                col_mean[j] += d2;
                grand_mean += d2;
            }
        }
        for (auto& v : row_mean) v /= T(n_loci_);
        for (auto& v : col_mean) v /= T(n_loci_);
        grand_mean /= T(n_loci_ * n_loci_);

        matrix<T, 0> B(n_loci_, n_loci_);
        for (int i = 0; i < n_loci_; ++i) {
            for (int j = 0; j < n_loci_; ++j) {
                T d2 = D[i][j] * D[i][j];
                B[i][j] = -(d2 - row_mean[i] - col_mean[j] + grand_mean) / T{2};
            }
        }

        // Eigen decomposition of B
        auto [eigvecs, eigvals] = symmetric_eigen_decompose(B);

        // Take top dim eigenvectors scaled by sqrt(eigenvalue)
        std::vector<point<T, 3>> positions(n_loci_);
        for (int i = 0; i < n_loci_; ++i) {
            for (int d = 0; d < std::min(dim, 3); ++d) {
                positions[i][d] = eigvecs[i][d] * std::sqrt(std::max(eigvals[d], T{0}));
            }
        }

        return positions;
    }
};

// Sequence alignment via dynamic programming (Smith–Waterman)
template <std::floating_point T>
struct alignment_result {
    int query_start, ref_start;
    int query_end, ref_end;
    T score;
    std::string cigar;  // compact alignment representation
};

template <std::floating_point T>
alignment_result<T> smith_waterman(
    std::string_view query,
    std::string_view reference,
    T match_score = T{2},
    T mismatch_penalty = T{-1},
    T gap_open = T{-2},
    T gap_extend = T{-1}
) {
    int m = static_cast<int>(query.size());
    int n = static_cast<int>(reference.size());

    // Score matrix
    std::vector<std::vector<T>> S(m + 1, std::vector<T>(n + 1, T{0}));
    T best_score = T{0};
    int best_i = 0, best_j = 0;

    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            T diag = S[i - 1][j - 1] +
                (query[i - 1] == reference[j - 1] ? match_score : mismatch_penalty);
            T up = S[i - 1][j] + gap_open;
            T left = S[i][j - 1] + gap_open;

            S[i][j] = std::max({T{0}, diag, up, left});
            if (S[i][j] > best_score) {
                best_score = S[i][j];
                best_i = i;
                best_j = j;
            }
        }
    }

    return {
        .query_start = best_i,
        .ref_start = best_j,
        .score = best_score
    };
}

} // namespace geom
```

## 66.6 Applications

- **Genome assembly**: reconstructing genomes from sequencing reads
- **Comparative genomics**: structural variant detection
- **Phylogenomics**: building evolutionary trees
- **3D genomics**: understanding nuclear organization

## References

1. Compeau, P. E. C., Pevzner, P. A., Tesler, G. How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology* 29(11):987–991, 2011.
2. Saitou, N., Nei, M. The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution* 4(4):406–425, 1987.
3. Lieberman-Aiden, E. et al. Comprehensive mapping of long-range interactions reveals folding principles of the human genome. *Science* 326(5950):289–293, 2009.
4. Smith, T. F., Waterman, M. S. Identification of common molecular subsequences. *J. Molecular Biology* 147(1):195–197, 1981.
