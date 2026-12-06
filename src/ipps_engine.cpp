#include "kmer/ipps_engine.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iomanip>

namespace kmer {

// ─────────────────────────────────────────────
// 构造函数
// ─────────────────────────────────────────────

SSNPathManager::SSNPathManager(const IPPSConfig& cfg) : cfg_(cfg) {}

// ─────────────────────────────────────────────
// buildGraph
// ─────────────────────────────────────────────

void SSNPathManager::buildGraph(const std::vector<uint32_t>&    node_ids,
                                const std::vector<uint32_t>&    genome_ids,
                                const std::vector<IPPSRawEdge>& raw_edges,
                                const std::vector<std::string>& protein_ids)
{
    assert(node_ids.size() == genome_ids.size());

    const uint32_t n = static_cast<uint32_t>(node_ids.size());
    nodes_.resize(n);
    adj_.assign(n, {});
    global_to_local_.clear();
    global_to_local_.reserve(n);
    edge_weight_lookup_.clear();
    edge_weight_lookup_.reserve(raw_edges.size() * 2);

    // 计算最大边权重（用于 DFS 乐观下界剪枝）
    max_edge_weight_ = 0.0f;
    for (const auto& e : raw_edges) {
        if (e.weight > max_edge_weight_) max_edge_weight_ = e.weight;
    }

    // 建立全局 ID → 局部 ID 映射，初始化节点；同时建立 genome_id → 局部 genome 索引映射
    genome_to_local_.clear();
    num_genomes_ = 0;
    for (uint32_t i = 0; i < n; ++i) {
        global_to_local_[node_ids[i]] = i;
        nodes_[i].id               = node_ids[i];
        nodes_[i].genome_id        = genome_ids[i];
        nodes_[i].usage_count      = 0.0f;
        nodes_[i].is_cooled_down   = false;
        nodes_[i].effective_degree = 0.0f;
        if (genome_to_local_.find(genome_ids[i]) == genome_to_local_.end()) {
            genome_to_local_[genome_ids[i]] = num_genomes_++;
        }
    }

    // 填充蛋白 ID 映射（用于 exportTSV 输出）
    global_to_protein_id_.clear();
    if (!protein_ids.empty()) {
        // 填充全局 ID → 蛋白 ID 映射
        for (uint32_t i = 0; i < n; ++i) {
            global_to_protein_id_[node_ids[i]] = protein_ids[static_cast<size_t>(i)];
        }
    } else {
        // 如果没有提供蛋白 ID，生成数字索引字符串
        for (uint32_t i = 0; i < n; ++i) {
            global_to_protein_id_[node_ids[i]] = std::to_string(node_ids[i]);
        }
    }

    // 填充邻接表（无向边 → 双向有向边）
    for (const auto& e : raw_edges) {
        auto it_u = global_to_local_.find(e.u);
        auto it_v = global_to_local_.find(e.v);
        if (it_u == global_to_local_.end() || it_v == global_to_local_.end()) continue;
        uint32_t lu = it_u->second;
        uint32_t lv = it_v->second;
        adj_[lu].push_back({lv, e.weight});
        adj_[lv].push_back({lu, e.weight});
        uint64_t key_uv = (static_cast<uint64_t>(lu) << 32) | lv;
        uint64_t key_vu = (static_cast<uint64_t>(lv) << 32) | lu;
        edge_weight_lookup_[key_uv] = e.weight;
        edge_weight_lookup_[key_vu] = e.weight;
    }

    // 按 original_weight 降序预排序邻接表（DFS 优先探索高权邻居）
    for (auto& nbrs : adj_) {
        std::sort(nbrs.begin(), nbrs.end(),
                  [](const IPPSEdge& a, const IPPSEdge& b) {
                      return a.original_weight > b.original_weight;
                  });
    }

    buildPenaltyLookup();
    initEffectiveDegrees();
}

// ─────────────────────────────────────────────
// buildPenaltyLookup
// ─────────────────────────────────────────────

void SSNPathManager::buildPenaltyLookup()
{
    // cnt 最大值：两个节点各自 usage_count 均达到 cooldown（浮点截断后索引范围不变）
    const int max_cnt = cfg_.cooldown * 2 + 2;
    penalty_lookup_.resize(static_cast<size_t>(max_cnt + 1));
    for (int cnt = 0; cnt <= max_cnt; ++cnt) {
        float val = 1.0f - cfg_.penalty_step * static_cast<float>(cnt);
        penalty_lookup_[static_cast<size_t>(cnt)] = (val > 0.0f) ? val : 0.0f;
    }
}

// ─────────────────────────────────────────────
// initEffectiveDegrees
// ─────────────────────────────────────────────

void SSNPathManager::initEffectiveDegrees()
{
    for (uint32_t i = 0; i < static_cast<uint32_t>(nodes_.size()); ++i) {
        recomputeEffectiveDegree(i);
    }
}

// ─────────────────────────────────────────────
// getEffectiveWeight
// ─────────────────────────────────────────────

float SSNPathManager::getEffectiveWeight(uint32_t lu, uint32_t lv, float w) const
{
    float cnt_f = nodes_[lu].usage_count + nodes_[lv].usage_count;
    if (cnt_f < 0.0f) cnt_f = 0.0f;
    size_t idx = static_cast<size_t>(cnt_f);
    float factor = (idx < penalty_lookup_.size()) ? penalty_lookup_[idx] : 0.0f;
    return w * factor;
}

// ─────────────────────────────────────────────
// recomputeEffectiveDegree
// ─────────────────────────────────────────────

void SSNPathManager::recomputeEffectiveDegree(uint32_t local_id)
{
    float deg = 0.0f;
    for (const auto& e : adj_[local_id]) {
        deg += getEffectiveWeight(local_id, e.to, e.original_weight);
    }
    nodes_[local_id].effective_degree = deg;
}

// ─────────────────────────────────────────────
// makePathKey（基于排序后的节点集合生成 key）
// ─────────────────────────────────────────────

std::string SSNPathManager::makePathKey(const std::vector<uint32_t>& node_ids) const
{
    if (node_ids.empty()) return std::string();

    // 拷贝后排序，确保不同顺序的同一节点集合产生相同的 key
    std::vector<uint32_t> sorted_ids(node_ids);
    std::sort(sorted_ids.begin(), sorted_ids.end());

    // 拼接为字符串：uint32_t 最大 10 位数字 + 分隔符，预留 12 字符
    std::string key;
    key.reserve(sorted_ids.size() * 12);
    for (size_t i = 0; i < sorted_ids.size(); ++i) {
        if (i > 0) key += ',';
        key += std::to_string(sorted_ids[i]);
    }
    return key;
}

// ─────────────────────────────────────────────
// scorePath
// ─────────────────────────────────────────────

float SSNPathManager::scorePath(const std::vector<uint32_t>& path,
                                const std::vector<float>&    edge_weights) const
{
    if (path.size() < 2 || edge_weights.empty()) return 0.0f;
    float sum_w = 0.0f;
    for (float w : edge_weights) sum_w += w;
    float mean_w = sum_w / static_cast<float>(edge_weights.size());
    float length  = static_cast<float>(path.size());
    // Score = mean_w × length^(alpha - 1)
    return mean_w * std::pow(length, cfg_.alpha - 1.0f);
}

// ─────────────────────────────────────────────
// selectTopKStarts
// ─────────────────────────────────────────────

std::vector<uint32_t> SSNPathManager::selectTopKStarts(int k) const
{
    std::vector<std::pair<float, uint32_t>> pool;
    pool.reserve(nodes_.size());
    for (uint32_t i = 0; i < static_cast<uint32_t>(nodes_.size()); ++i) {
        if (!nodes_[i].is_cooled_down) {
            pool.emplace_back(nodes_[i].effective_degree, i);
        }
    }
    if (pool.empty()) return {};

    int take = std::min(k, static_cast<int>(pool.size()));
    std::partial_sort(pool.begin(), pool.begin() + take, pool.end(),
                      [](const auto& a, const auto& b) { return a.first > b.first; });

    std::vector<uint32_t> result;
    result.reserve(static_cast<size_t>(take));
    for (int i = 0; i < take; ++i) {
        result.push_back(pool[static_cast<size_t>(i)].second);
    }
    return result;
}

// ─────────────────────────────────────────────
// greedyExtendFrom（从指定起点贪心扩展一条哈密顿路径）
// ─────────────────────────────────────────────

PathResult SSNPathManager::greedyExtendFrom(uint32_t start, float alpha, float beta) const
{
    const uint32_t n = static_cast<uint32_t>(nodes_.size());
    PathResult pr;
    if (n == 0 || start >= n) return pr;

    std::vector<bool> node_visited(n, false);
    std::unordered_set<uint32_t> genome_visited;
    // 单基因组子图：genome_visited 约束无意义，跳过检查
    const bool need_genome_check = (num_genomes_ > 1);

    pr.node_ids.push_back(start);
    node_visited[start] = true;
    if (need_genome_check) genome_visited.insert(nodes_[start].genome_id);

    uint32_t cur = start;
    while (true) {
        uint32_t best_next   = UINT32_MAX;
        float    best_score  = -1.0f;
        float    best_ew     = 0.0f;  // 保存 effective weight

        for (const auto& e : adj_[cur]) {
            if (node_visited[e.to]) continue;
            if (need_genome_check && genome_visited.count(nodes_[e.to].genome_id)) continue;

            float ew_cur = getEffectiveWeight(cur, e.to, e.original_weight);
            if (ew_cur <= 0.0f) continue;

            float future_potential = 0.0f;
            uint32_t neighbor_count = static_cast<uint32_t>(adj_[e.to].size());
            if (neighbor_count > 1) {
                future_potential = nodes_[e.to].effective_degree
                                / static_cast<float>(neighbor_count);
            } else {
                future_potential = nodes_[e.to].effective_degree;
            }

            float total_score = alpha * ew_cur + beta * future_potential;

            if (total_score > best_score) {
                best_score = total_score;
                best_next  = e.to;
                best_ew    = ew_cur;  // 保存 effective weight
            }
        }

        if (best_next == UINT32_MAX || best_score <= 0.0f) break;

        pr.edge_weights.push_back(best_ew);  // 使用 effective weight
        pr.node_ids.push_back(best_next);
        node_visited[best_next] = true;
        if (need_genome_check) genome_visited.insert(nodes_[best_next].genome_id);
        cur = best_next;
    }

    pr.length = static_cast<int>(pr.node_ids.size());
    pr.score  = scorePath(pr.node_ids, pr.edge_weights);
    return pr;
}

// ─────────────────────────────────────────────
// greedyMultiStart（多起点贪心 + 2-opt 局部优化）
// ─────────────────────────────────────────────

PathResult SSNPathManager::greedyMultiStart(float alpha, float beta, int max_restarts) const
{
    const uint32_t n = static_cast<uint32_t>(nodes_.size());
    PathResult best;
    best.score = -1.0f;
    if (n == 0) return best;

    // 候选起点池：按 effective_degree 降序。max_restarts <= 0 时使用 top_k_starts 配置值
    int restarts = (max_restarts <= 0) ? cfg_.top_k_starts : max_restarts;
    auto pool = selectTopKStarts(restarts);
    if (pool.empty()) return best;

    for (uint32_t start : pool) {
        PathResult p = greedyExtendFrom(start, alpha, beta);
        if (p.length >= 2) {
            p = twoOptImprove(p);
            if (p.score > best.score) {
                best = p;
            }
            if (best.length == static_cast<int>(n)) break; // 已达哈密顿路径，提前退出
        }
    }

    return best;
}

// ─────────────────────────────────────────────
// rebuildEdgeWeights（按节点序列重新查表重建边权重）
// 邻接表结构：adj_[u] 存的是 (to, original_weight)
// 这里返回的是路径各边的 original_weight（用于 scorePath）
// ─────────────────────────────────────────────

std::vector<float> SSNPathManager::rebuildEdgeWeights(const std::vector<uint32_t>& path) const
{
    std::vector<float> weights;
    weights.reserve(path.size() - 1);

    for (size_t i = 0; i + 1 < path.size(); ++i) {
        uint64_t key = (static_cast<uint64_t>(path[i]) << 32) | path[i + 1];
        auto it = edge_weight_lookup_.find(key);
        weights.push_back((it != edge_weight_lookup_.end()) ? it->second : 0.0f);
    }
    return weights;
}

// ─────────────────────────────────────────────
// twoOptImprove（2-opt 局部搜索：路径上任意两节点之间翻转）
// ─────────────────────────────────────────────

PathResult SSNPathManager::twoOptImprove(PathResult path) const
{
    const size_t len = path.node_ids.size();
    if (len < 4) return path;

    bool improved = true;
    int max_iterations = 50;
    int iter = 0;

    while (improved && iter < max_iterations) {
        improved = false;
        ++iter;
        for (size_t i = 0; i + 2 < len; ++i) {
            for (size_t j = i + 2; j < len; ++j) {
                // 反转 [i+1, j] 段
                std::vector<uint32_t> new_path = path.node_ids;
                std::reverse(new_path.begin() + i + 1, new_path.begin() + j + 1);

                PathResult new_pr;
                new_pr.node_ids = std::move(new_path);
                new_pr.edge_weights = rebuildEdgeWeights(new_pr.node_ids);
                new_pr.length = static_cast<int>(new_pr.node_ids.size());
                new_pr.score  = scorePath(new_pr.node_ids, new_pr.edge_weights);

                if (new_pr.score > path.score) {
                    path = std::move(new_pr);
                    improved = true;
                }
            }
        }
    }
    return path;
}

// ─────────────────────────────────────────────
// dfs（受限 Top-K DFS）
// ─────────────────────────────────────────────

void SSNPathManager::dfs(uint32_t               cur,
                         std::vector<bool>&     genome_visited,
                         std::vector<bool>&     node_visited,
                         std::vector<uint32_t>& current_path,
                         std::vector<float>&    current_edges,
                         std::vector<std::pair<float,size_t>>& candidates,
                         std::vector<std::vector<uint32_t>>&   path_pool,
                         std::vector<std::vector<float>>&      edge_pool,
                         int&                   nodes_visited,
                         float&                 global_best_score) const
{
    if (nodes_visited >= cfg_.dfs.max_nodes_visited) return;
    if (static_cast<int>(current_path.size()) >= cfg_.dfs.max_depth) return;

    ++nodes_visited;

    // ── 乐观下界剪枝 ─────────────────────────────────────────────
    if (current_path.size() >= 2) {
        float cur_sum_w = 0.0f;
        for (float w : current_edges) cur_sum_w += w;
        size_t cur_len = current_path.size();

        size_t max_remaining = 0;
        for (const auto& e : adj_[cur]) {
            if (node_visited[e.to]) continue;
            uint32_t gid = nodes_[e.to].genome_id;
            uint32_t glocal = genome_to_local_.at(gid);
            if (genome_visited[glocal]) continue;
            float ew = getEffectiveWeight(cur, e.to, e.original_weight);
            if (ew > 0.0f) ++max_remaining;
        }

        size_t optimistic_len = cur_len + max_remaining;
        float optimistic_sum = cur_sum_w + static_cast<float>(max_remaining) * max_edge_weight_;
        // 修复: 分母用"边数"(len-1), 与 scorePath 保持一致。
        // 之前用节点数 len, 在 alpha=2 时长度奖励项被抵消, 乐观分退化成裸边权和,
        // 导致完整路径(如 len=50)在叶子处被误剪, 只剩 len=49。
        const size_t optimistic_edges = (optimistic_len > 1) ? (optimistic_len - 1) : 1;
        float optimistic_mean = optimistic_sum / static_cast<float>(optimistic_edges);
        float optimistic_score = optimistic_mean * std::pow(static_cast<float>(optimistic_len), cfg_.alpha - 1.0f);

        // 乐观下界剪枝：若最佳可能的得分仍不超过已知的全局最优，则剪枝返回。
        // 注意：使用 < 而非 <=，避免在得分恰好相等时错误剪枝导致候选丢失。
        // 此外，若乐观得分已低于当前已知最优，继续搜索也可能找到略次的解，
        // 这对于多样性是有益的，因此本条件已调整为 < 而非 <=。
        if (global_best_score > 0.0f && optimistic_score < global_best_score) {
            return;
        }
    }
    // ─────────────────────────────────────────────────────────────

    // 将当前路径（长度 >= 2）作为候选，维护 top_k_paths 的 min-heap
    if (current_path.size() >= 2) {
        float score = scorePath(current_path, current_edges);

        auto cmp = [](const std::pair<float,size_t>& a, const std::pair<float,size_t>& b) {
            return a.first > b.first; // min-heap：堆顶是最小 score
        };
        if (static_cast<int>(candidates.size()) < cfg_.dfs.top_k_paths) {
            size_t idx = path_pool.size();
            path_pool.push_back(current_path);
            edge_pool.push_back(current_edges);
            candidates.push_back({score, idx});
            std::push_heap(candidates.begin(), candidates.end(), cmp);
            if (score > global_best_score) global_best_score = score;
        } else if (score > candidates.front().first) {
            std::pop_heap(candidates.begin(), candidates.end(), cmp);
            size_t idx = candidates.back().second;
            path_pool[idx] = current_path;
            edge_pool[idx] = current_edges;
            candidates.back() = {score, idx};
            std::push_heap(candidates.begin(), candidates.end(), cmp);
            if (score > global_best_score) global_best_score = score;
        }
    }

    // ── 遍历邻居（邻接表已按 original_weight 降序预排序）─────────────────
    // 注意：当 num_genomes_ == 1 时，所有节点都属于同一基因组，
    //     genome_visited 约束没有意义（每个节点本身即唯一节点），
    //     放宽为仅通过 node_visited 避免重复访问，以允许 DFS
    //     在单基因组子图上也能找到完整路径。
    const bool need_genome_check = (num_genomes_ > 1);
    for (const auto& e : adj_[cur]) {
        uint32_t lv = e.to;

        if (node_visited[lv]) continue;

        uint32_t glocal = UINT32_MAX;
        if (need_genome_check) {
            uint32_t gid = nodes_[lv].genome_id;
            glocal = genome_to_local_.at(gid);
            if (genome_visited[glocal]) continue;
        }

        float ew = getEffectiveWeight(cur, lv, e.original_weight);
        if (ew <= 0.0f) continue;

        if (need_genome_check) {
            genome_visited[glocal] = true;
        }

        node_visited[lv] = true;
        current_path.push_back(lv);
        current_edges.push_back(ew);  // 使用 effective weight

        dfs(lv, genome_visited, node_visited,
            current_path, current_edges, candidates, path_pool, edge_pool,
            nodes_visited, global_best_score);

        current_path.pop_back();
        current_edges.pop_back();
        node_visited[lv] = false;
        if (need_genome_check) {
            genome_visited[glocal] = false;
        }
    }
}

// ─────────────────────────────────────────────
// applyPenalty
// ─────────────────────────────────────────────

void SSNPathManager::applyPenalty(const std::vector<uint32_t>& path)
{
    std::unordered_set<uint32_t> affected;
    const int last = static_cast<int>(path.size()) - 1;

    for (int i = 0; i <= last; ++i) {
        uint32_t nid = path[static_cast<size_t>(i)];
        // 端点也统一惩罚 1.0（原 0.5 会让端点 effective_degree 惩罚后仍最高，
        // 挤掉下一个 OG 节点的起点名额，导致第二条路径挖不出来）
        nodes_[nid].usage_count += 1.0f;
        if (nodes_[nid].usage_count >= cfg_.cooldown) {
            nodes_[nid].is_cooled_down = true;
        }
        affected.insert(nid);
        for (const auto& e : adj_[nid]) {
            affected.insert(e.to);
        }
    }

    for (uint32_t nid : affected) {
        recomputeEffectiveDegree(nid);
    }
}

// ─────────────────────────────────────────────
// run（迭代主循环）
// ─────────────────────────────────────────────

IPPSResult SSNPathManager::run()
{
    IPPSResult result;
    float prev_best_score  = -1.0f;
    int   no_improve_count = 0;

    // 路径去重集合：存储已添加路径的节点 ID 列表哈希
    std::unordered_set<std::string> seen_paths;

    // 计算图密度，高密度图（≥0.8）使用贪心哈密顿路径作为第一条路径
    const uint32_t n = static_cast<uint32_t>(nodes_.size());
    const size_t   total_edges = [&]() {
        size_t cnt = 0;
        for (const auto& nbrs : adj_) cnt += nbrs.size();
        return cnt / 2; // 无向图，双向边各计一次
    }();
    const size_t max_edges = (n > 1) ? static_cast<size_t>(n) * (n - 1) / 2 : 0;
    const float  density   = (max_edges > 0)
        ? static_cast<float>(total_edges) / static_cast<float>(max_edges)
        : 0.0f;

    if (density >= 0.95f) {
        // 极高密度图（>= 0.95）：多起点贪心 + 2-opt 局部优化
        // 阈值从 0.8 提到 0.95，让更多情况触发 DFS + 回溯
        PathResult greedy = greedyMultiStart();
        if (greedy.length >= cfg_.min_length) {
            // 检查跨越基因组数
            std::unordered_set<uint32_t> greedy_genomes;
            for (uint32_t nid : greedy.node_ids)
                greedy_genomes.insert(nodes_[nid].genome_id);
            if (static_cast<int>(greedy_genomes.size()) >= cfg_.min_genomes) {
                // 关键修复：greedyMultiStart 返回的是 LOCAL ID 路径，
                // 在做 GLOBAL ID 转换之前，必须完成基于 LOCAL ID 的操作
                // （重新查表重建边权重、应用惩罚），否则会导致：
                //   1. rebuildEdgeWeights(global_ids) 在 edge_weight_lookup_
                //      中查不到（GLOBAL ≠ LOCAL），返回全 0，破坏 HGT 检测
                //      和 TSV 输出
                //   2. applyPenalty(global_ids) 用 GLOBAL ID 作下标访问 nodes_，
                //      越界访问造成 UB（局部数组通常 n<256，GLOBAL ID 可能远大于 n）

                // 保存 LOCAL ID 副本，用于 applyPenalty（必须在转换前保存）
                const std::vector<uint32_t> local_path = greedy.node_ids;

                // 重建边权重：使用 LOCAL ID 查表，得到 original_weight
                greedy.edge_weights = rebuildEdgeWeights(local_path);

                // 转换为 GLOBAL ID
                std::vector<uint32_t> global_ids;
                global_ids.reserve(local_path.size());
                for (uint32_t nid : local_path) {
                    global_ids.push_back(nodes_[nid].id);
                }

                // 检查重复后添加（使用基于集合的 key，区分不同遍历顺序但相同节点集）
                std::string path_key = makePathKey(global_ids);
                if (seen_paths.count(path_key) == 0) {
                    seen_paths.insert(path_key);
                    greedy.node_ids = std::move(global_ids);
                    result.paths.push_back(greedy);
                    ++result.total_iterations;
                }

                // 用 LOCAL ID 应用惩罚（不再用已被转为 GLOBAL 的 greedy.node_ids）
                applyPenalty(local_path);
                prev_best_score = greedy.score;
            }
        } else {
            // Greedy 失败（路径长度 < min_length）：不要立即返回，
            // 继续到下面的 while(true) DFS 循环。DFS 有回溯能力，
            // 可能找到贪心策略遗漏的较长路径。
            // result.stop_reason = "min_length";
            // return result;
        }
    }

    while (true) {
        // 1. 选取候选起点
        auto starts = selectTopKStarts(cfg_.top_k_starts);
        if (starts.empty()) {
            result.stop_reason = "all_cooled";
            break;
        }

        // 2. 对每个起点执行受限 DFS，收集全局最优路径
        PathResult best_path;
        best_path.score = -1.0f;

        for (uint32_t start : starts) {
            const uint32_t n_nodes   = static_cast<uint32_t>(nodes_.size());
            std::vector<bool>     genome_visited(num_genomes_, false);
            std::vector<bool>     node_visited(n_nodes, false);
            std::vector<uint32_t> current_path;
            std::vector<float>    current_edges;
            std::vector<std::pair<float,size_t>> candidates;
            std::vector<std::vector<uint32_t>>   path_pool;
            std::vector<std::vector<float>>      edge_pool;
            int nodes_visited = 0;
            // 每个起点使用独立的剪枝下界，避免前一起点的最优解阻塞后续起点的探索。
            // 这在高密度图（完整图或近完整图）中尤为重要，因为后续起点可能找到与前一起点
            // 评分相近但节点集合不同的路径，对增加解的多样性很有价值。
            float start_best_score = -1.0f;

            uint32_t start_glocal = genome_to_local_.at(nodes_[start].genome_id);
            genome_visited[start_glocal] = true;
            node_visited[start] = true;
            current_path.push_back(start);

            dfs(start, genome_visited, node_visited,
                current_path, current_edges, candidates, path_pool, edge_pool,
                nodes_visited, start_best_score);

            for (const auto& [score, idx] : candidates) {
                if (score > best_path.score) {
                    best_path.score        = score;
                    best_path.node_ids     = path_pool[idx];
                    best_path.edge_weights = edge_pool[idx];
                    best_path.length       = static_cast<int>(path_pool[idx].size());
                }
            }
        }

        // 3. 停止条件：路径长度不足
        if (best_path.score < 0.0f || best_path.length < cfg_.min_length) {
            result.stop_reason = "min_length";
            break;
        }

        // 3b. 过滤：路径跨越基因组数不足
        {
            std::unordered_set<uint32_t> path_genomes;
            for (uint32_t nid : best_path.node_ids)
                path_genomes.insert(nodes_[nid].genome_id);
            if (static_cast<int>(path_genomes.size()) < cfg_.min_genomes) {
                applyPenalty(best_path.node_ids);
                ++no_improve_count;  // 计入无改进次数，避免无限循环
                continue;
            }
        }

        // 4. 停止条件：连续多轮无显著提升
        if (prev_best_score > 0.0f) {
            float improve = (best_path.score - prev_best_score) / prev_best_score;
            if (improve < cfg_.score_thresh) {
                ++no_improve_count;
            } else {
                no_improve_count = 0;
            }
        }
        if (no_improve_count >= cfg_.stop_rounds) {
            result.stop_reason = "score_plateau";
            break;
        }
        prev_best_score = best_path.score;

        // 5. 记录本轮最优路径（局部 ID → 全局 ID）
        // 关键修复：best_path 是 LOCAL ID，必须先保存 LOCAL 副本用于
        // rebuildEdgeWeights（edge_weight_lookup_ 按 LOCAL ID 存）和 applyPenalty，
        // 否则转换后调用会导致查表失败 / 越界 UB。
        const std::vector<uint32_t> local_path = best_path.node_ids;

        PathResult global_pr = best_path;
        for (auto& nid : global_pr.node_ids) {
            nid = nodes_[nid].id;
        }
        // 用 LOCAL ID 重建边权重，得到真实的 original_weight（与 GLOBAL ID 转换无关）
        global_pr.edge_weights = rebuildEdgeWeights(local_path);

        // 检查路径是否重复（去重）：基于节点集合（set）而非序列（sequence）
        // 这样 dense graph（如 OG1175 的近完全图）下，多轮 DFS 找到的不同
        // 遍历顺序但相同节点集的路径被识别为重复。
        const std::string path_key = makePathKey(global_pr.node_ids);

        // ── 多样性过滤（防"假多样性"备份路径）───────────────────────
        // 与上一条已保留路径比较：
        //   1. 分数比：score(path2) < score(path1) × min_score_ratio → 视为备份路径，终止
        //   2. 拓扑相似：Jaccard(path1, path2) > max_path_similarity → 视为换蛋白太少，跳过本轮
        // 设计意图：小家族（≈ 1:1 单拷贝）图结构本身没有别的选择，强行挖出"路径2"是假多样性。
        if (!result.paths.empty()) {
            const auto& prev = result.paths.front();  // paths 已按 score 降序，第一条即最优

            // 检查 1：分数门（绝对质量）。不通过 → break（避免无效搜索）
            if (prev.score > 0.0f &&
                global_pr.score < prev.score * cfg_.min_score_ratio) {
                ++no_improve_count;
                if (no_improve_count >= cfg_.stop_rounds) {
                    result.stop_reason = "score_plateau";
                    break;
                }
                continue;  // 跳过本轮，看下一轮是否能找到更优的
            }

            // 检查 2：拓扑门（多样性）。不通过 → continue（再试一轮）
            float jac = jaccardSimilarity(prev.node_ids, global_pr.node_ids);
            if (jac > cfg_.max_path_similarity) {
                ++no_improve_count;
                if (no_improve_count >= cfg_.stop_rounds) {
                    result.stop_reason = "score_plateau";
                    break;
                }
                continue;
            }
        }
        // ─────────────────────────────────────────────────────────────

        if (seen_paths.count(path_key) == 0) {
            seen_paths.insert(path_key);
            result.paths.push_back(global_pr);
            ++result.total_iterations;
            // 6a. 应用惩罚（使用 LOCAL ID，applyPenalty 期望 LOCAL ID 作下标）
            applyPenalty(local_path);
        } else {
            // 6b. 重复路径处理：
            //     - 不再施加惩罚，避免对同一节点集重复惩罚导致 effective_degree 退化到 0
            //     - 计入 no_improve_count，加速 score_plateau 停止条件的触发
            //     - 立即检查停止条件，避免在 dense graph 中陷入"找到相同集但不同顺序"的死循环
            ++no_improve_count;
            if (no_improve_count >= cfg_.stop_rounds) {
                result.stop_reason = "score_plateau";
                break;
            }
            // 不应用惩罚，直接进入下一轮（图中状态未变，DFS 会再次找到相同的节点集）
        }
    }

    // 按 score 降序排列
    std::sort(result.paths.begin(), result.paths.end(),
              [](const PathResult& a, const PathResult& b) {
                  return a.score > b.score;
              });

    return result;
}

// ─────────────────────────────────────────────
// jaccardSimilarity（计算两条路径节点集合的 Jaccard 相似度）
// ─────────────────────────────────────────────

float SSNPathManager::jaccardSimilarity(const std::vector<uint32_t>& a,
                                         const std::vector<uint32_t>& b)
{
    if (a.empty() && b.empty()) return 1.0f;
    if (a.empty() || b.empty()) return 0.0f;

    std::unordered_set<uint32_t> sa(a.begin(), a.end());
    std::unordered_set<uint32_t> sb(b.begin(), b.end());

    size_t inter = 0;
    for (auto x : sa) {
        if (sb.count(x)) ++inter;
    }
    size_t uni = sa.size() + sb.size() - inter;
    return (uni > 0) ? static_cast<float>(inter) / static_cast<float>(uni) : 0.0f;
}

// ─────────────────────────────────────────────
// exportTSV（输出路径到TSV，包含边权重和HGT候选检测）
// ─────────────────────────────────────────────
// detectHGTStrict：严格版HGT检测
// 1. 首尾节点相连形成环，完整评估所有节点
// 2. 节点被标记为HGT候选的条件：与前后两个邻居的边权重都低于阈值
// 3. 使用真实的边权重（从路径边权重数组获取）
// 4. std_multiplier: 阈值系数（mean - N*std），默认使用 cfg_.hgt_std_thresh
// ─────────────────────────────────────────────
std::vector<bool> SSNPathManager::detectHGTStrict(const std::vector<uint32_t>& node_ids,
                                                   const std::vector<float>& edge_weights,
                                                   float std_multiplier) const {
    // 使用默认值
    if (std_multiplier < 0.0f) {
        std_multiplier = cfg_.hgt_std_thresh;
    }
    
    size_t num_nodes = node_ids.size();
    std::vector<bool> is_hgt(num_nodes, false);
    
    if (edge_weights.size() < 2 || num_nodes < 3) return is_hgt;
    
    // 计算均值和标准差
    float sum = 0.0f;
    for (float w : edge_weights) sum += w;
    float mean = sum / static_cast<float>(edge_weights.size());
    
    float var_sum = 0.0f;
    for (float w : edge_weights) {
        float diff = w - mean;
        var_sum += diff * diff;
    }
    float std = std::sqrt(var_sum / static_cast<float>(edge_weights.size()));
    
    // 阈值：低于 mean - std_multiplier*std 的边标记为异常
    float threshold = mean - std_multiplier * std;
    
    // 环形边权重：首尾相连使用第一条边和最后一条边
    // edge_weights[i] 连接 node_ids[i] 和 node_ids[i+1]
    float first_edge_weight = edge_weights[0];           // 节点0和节点1之间的边
    float last_edge_weight = edge_weights[num_nodes-2];  // 最后两个节点之间的边
    
    for (size_t j = 0; j < num_nodes; ++j) {
        float left_weight;
        float right_weight;
        
        if (j == 0) {
            // 首节点：左边是最后一条边，右边是第一条边
            left_weight = last_edge_weight;
            right_weight = first_edge_weight;
        } else if (j == num_nodes - 1) {
            // 尾节点：左边是倒数第二条边，右边是第一条边（首尾相连）
            left_weight = edge_weights[num_nodes - 2];  // j-1 = num_nodes-2
            right_weight = first_edge_weight;
        } else {
            // 中间节点：左右边都在 edge_weights 中
            left_weight = edge_weights[j - 1];
            right_weight = edge_weights[j];
        }
        
        // 左右边都是异常的才标记
        if (left_weight < threshold && right_weight < threshold) {
            is_hgt[j] = true;
        }
    }
    
    return is_hgt;
}

void SSNPathManager::exportTSV(const IPPSResult&  result,
                              const std::string& og_id,
                              std::ostream&      out) const
{
    // 注意：不输出表头，表头由调用方控制
    
    for (size_t i = 0; i < result.paths.size(); ++i) {
        const auto& pr = result.paths[i];
        
        // 检测HGT候选（严格版：首尾相连形成环，节点必须与左右两个邻居的边都异常）
        std::vector<bool> hgt_flags = detectHGTStrict(pr.node_ids, pr.edge_weights);
        
        out << og_id << "\t"
            << (i + 1) << "\t"
            << std::fixed << std::setprecision(6) << pr.score << "\t"
            << pr.length << "\t";
        
        // 输出蛋白ID列表
        for (size_t j = 0; j < pr.node_ids.size(); ++j) {
            if (j > 0) out << ",";
            auto it = global_to_protein_id_.find(pr.node_ids[j]);
            if (it != global_to_protein_id_.end()) {
                out << it->second;
            } else {
                out << pr.node_ids[j];
            }
        }
        out << "\t";
        
        // 输出边权重列表
        for (size_t j = 0; j < pr.edge_weights.size(); ++j) {
            if (j > 0) out << ",";
            out << std::fixed << std::setprecision(4) << pr.edge_weights[j];
        }
        out << "\t";
        
        // 输出HGT候选节点标记
        for (size_t j = 0; j < hgt_flags.size(); ++j) {
            if (j > 0) out << ",";
            out << (hgt_flags[j] ? "HGT" : "OK");
        }
        out << "\n";
    }
}

} // namespace kmer
