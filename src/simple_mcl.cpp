#include "kmer/protein_cluster.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <unordered_map>

namespace kmer {

namespace {

struct IntPairHash {
    std::size_t operator()(const std::pair<int, int>& key) const noexcept {
        return (static_cast<std::size_t>(static_cast<unsigned int>(key.first)) << 32) ^
               static_cast<std::size_t>(static_cast<unsigned int>(key.second));
    }
};

static std::vector<std::pair<int, double>> compute_successors(
        const std::vector<ProteinSketch>& proteins,
        const std::vector<std::vector<int>>& candidates,
        int node,
        double similarity_threshold,
        int top_k) {
    if (node < 0 || node >= static_cast<int>(proteins.size())) return {};
    const auto& h1 = proteins[node].hashes;
    if (h1.empty()) return {};

    std::vector<std::pair<int, double>> neighbors;
    neighbors.reserve(std::min<size_t>(top_k, candidates[node].size()));
    for (int j : candidates[node]) {
        if (j <= node) continue;
        const auto& h2 = proteins[j].hashes;
        if (h2.empty()) continue;

        size_t a = 0, b = 0, inter = 0;
        while (a < h1.size() && b < h2.size()) {
            if (h1[a] == h2[b]) { ++inter; ++a; ++b; }
            else if (h1[a] < h2[b]) ++a;
            else ++b;
        }
        size_t uni = h1.size() + h2.size() - inter;
        double sim = uni == 0 ? 0.0 : static_cast<double>(inter) / static_cast<double>(uni);
        if (sim >= similarity_threshold) {
            neighbors.emplace_back(j, sim);
        }
    }

    if (neighbors.empty()) return {};

    if (neighbors.size() > static_cast<size_t>(top_k)) {
        std::partial_sort(neighbors.begin(), neighbors.begin() + top_k, neighbors.end(),
                          [](const auto& a, const auto& b) { return a.second > b.second; });
        neighbors.resize(top_k);
    } else {
        std::sort(neighbors.begin(), neighbors.end(),
                  [](const auto& a, const auto& b) { return a.second > b.second; });
    }

    return neighbors;
}

static std::vector<std::vector<std::pair<int, double>>> build_undirected_graph(
        const std::vector<ProteinSketch>& proteins,
        const std::vector<std::vector<int>>& candidates,
        double similarity_threshold,
        int top_k,
        int n) {
    std::vector<std::vector<std::pair<int, double>>> neighbors(n);
    std::unordered_map<std::pair<int, int>, double, IntPairHash> edge_map;
    edge_map.reserve(n * top_k);

    for (int i = 0; i < n; ++i) {
        auto out = compute_successors(proteins, candidates, i, similarity_threshold, top_k);
        for (const auto& [j, sim] : out) {
            int a = std::min(i, j), b = std::max(i, j);
            auto key = std::make_pair(a, b);
            auto [it, inserted] = edge_map.emplace(key, sim);
            if (!inserted) {
                it->second = std::max(it->second, sim);
            }
        }
    }

    for (const auto& [key, sim] : edge_map) {
        int a = key.first, b = key.second;
        neighbors[a].emplace_back(b, sim);
        neighbors[b].emplace_back(a, sim);
    }

    for (int i = 0; i < n; ++i) {
        if (!neighbors[i].empty()) {
            std::sort(neighbors[i].begin(), neighbors[i].end());
        }
    }

    return neighbors;
}

}  // namespace

std::vector<std::vector<int>> run_simple_mcl(
        const std::vector<ProteinSketch>& proteins,
        const std::vector<std::vector<int>>& candidates,
        const SimpleMCLOptions& options,
        int threads) {
    const int n = static_cast<int>(proteins.size());
    if (n == 0) return {};

    auto neighbors = build_undirected_graph(proteins, candidates,
                                            options.similarity_threshold,
                                            options.top_k, n);

    {
      int64_t total_edges = 0;
      int max_degree = 0;
      int isolated = 0;
      for (int i = 0; i < n; ++i) {
        int deg = static_cast<int>(neighbors[i].size());
        total_edges += deg;
        max_degree = std::max(max_degree, deg);
        if (deg == 0) ++isolated;
      }
      std::cout << "[MCL] Graph edges: " << (total_edges / 2)
                << ", avg degree: " << (total_edges == 0 ? 0.0 : static_cast<double>(total_edges) / n)
                << ", max degree: " << max_degree
                << ", isolated nodes: " << isolated << "\n";
    }

    // Build stochastic transition matrix row-wise.
    std::vector<std::vector<std::pair<int, double>>> weights(n);
    std::vector<int> degrees(n, 0);
    for (int i = 0; i < n; ++i) {
        degrees[i] = static_cast<int>(neighbors[i].size());
        weights[i].reserve(degrees[i]);
        if (!neighbors[i].empty()) {
            double inv = 1.0 / static_cast<double>(degrees[i]);
            for (const auto& edge : neighbors[i]) {
                weights[i].emplace_back(edge.first, inv);
            }
        }
    }

    const double inflation_power = options.inflation;
    const double eps = std::max(options.epsilon, 1e-12);
    const int max_iters = std::max(1, options.max_iterations);

    for (int iter = 0; iter < max_iters; ++iter) {
        std::vector<std::vector<std::pair<int, double>>> next_weights(n);

        #pragma omp parallel for num_threads(threads) schedule(dynamic, 512)
        for (int i = 0; i < n; ++i) {
            if (weights[i].empty()) continue;

            std::unordered_map<int, double> temp;
            temp.reserve(weights[i].size() * 4);
            for (const auto& [k, w_ik] : weights[i]) {
                if (w_ik <= 0.0) continue;
                for (const auto& [j, w_kj] : weights[k]) {
                    temp[j] += w_ik * w_kj;
                }
            }

            if (temp.empty()) continue;

            std::vector<std::pair<double, int>> primed;
            primed.reserve(temp.size());
            for (const auto& [j, val] : temp) {
                primed.emplace_back(std::pow(std::max(val, 0.0), inflation_power), j);
            }

            std::sort(primed.begin(), primed.end(), std::greater<>());

            double primed_sum = 0.0;
            for (const auto& item : primed) {
                primed_sum += item.first;
            }

            std::vector<std::pair<int, double>> row;
            row.reserve(primed.size());
            if (primed_sum > 0.0) {
                for (const auto& item : primed) {
                    row.emplace_back(item.second, item.first / primed_sum);
                }
            } else {
                double uniform = 1.0 / static_cast<double>(primed.size());
                for (const auto& item : primed) {
                    row.emplace_back(item.second, uniform);
                }
            }
            next_weights[i] = std::move(row);
        }

        double max_change = 0.0;
        for (int i = 0; i < n; ++i) {
            const auto& old_row = weights[i];
            const auto& new_row = next_weights[i];
            const size_t sz = std::min(old_row.size(), new_row.size());
            double change = 0.0;
            for (size_t k = 0; k < sz; ++k) {
                change = std::max(change, std::abs(old_row[k].second - new_row[k].second));
            }
            max_change = std::max(max_change, change);
            weights[i] = std::move(next_weights[i]);
        }

        std::cout << "[MCL] Iter " << (iter + 1)
                  << " max_change=" << max_change << "\n";

        if (max_change < eps) {
            break;
        }
    }

    // Extract clusters via attractor/basin from final flow.
    std::vector<int> attractor(n, -1);
    for (int i = 0; i < n; ++i) {
      int best = i;
      double best_w = 0.0;
      for (const auto& [j, w] : weights[i]) {
        if (w > best_w) {
          best_w = w;
          best = j;
        }
      }
      if (best_w > 0.0) {
        attractor[i] = best;
      } else {
        attractor[i] = i;
      }
    }

    // Recursive attractor assignment until stable.
    bool changed = true;
    for (int iter = 0; iter < 16 && changed; ++iter) {
      changed = false;
      for (int i = 0; i < n; ++i) {
        int old = attractor[i];
        if (old < 0 || old >= n) continue;
        if (old == i) continue;
        int a = attractor[old];
        if (a != old) {
          attractor[i] = a;
          changed = true;
        }
      }
    }

    std::unordered_map<int, std::vector<int>> basins;
    basins.reserve(n);
    for (int i = 0; i < n; ++i) {
      int a = attractor[i];
      if (a < 0 || a >= n) a = i;
      basins[a].push_back(i);
    }

    std::vector<std::vector<int>> clusters;
    clusters.reserve(basins.size());
    for (auto& kv : basins) {
      clusters.push_back(std::move(kv.second));
    }

    {
      int max_size = 0;
      int min_size = n;
      int singleton = 0;
      int64_t total = 0;
      for (const auto& c : clusters) {
        int sz = static_cast<int>(c.size());
        max_size = std::max(max_size, sz);
        min_size = std::min(min_size, sz);
        if (sz == 1) ++singleton;
        total += sz;
      }
      std::cout << "[MCL] Extracted " << clusters.size()
                << " clusters, max=" << max_size
                << ", min=" << min_size
                << ", singleton=" << singleton
                << ", avg=" << (clusters.empty() ? 0.0 : static_cast<double>(total) / clusters.size())
                << "\n";
    }

    return clusters;
}

}  // namespace kmer
