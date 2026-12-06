#ifndef PARAMCL_IPPS_ENGINE_H
#define PARAMCL_IPPS_ENGINE_H

#include <vector>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <cstdint>

namespace kmer {

// ─────────────────────────────────────────────
// 数据结构
// ─────────────────────────────────────────────

/// 邻接表中的一条边（有向，局部 ID）
struct IPPSEdge {
    uint32_t to;
    float    original_weight;
};

/// 无向边三元组（全局 ID），用于 buildGraph 输入
struct IPPSRawEdge {
    uint32_t u;              ///< 全局节点 ID（源）
    uint32_t v;              ///< 全局节点 ID（目标）
    float    weight;
};

/// 图中的一个节点
struct IPPSNode {
    uint32_t id;
    uint32_t genome_id;
    float    usage_count    = 0.0f;   ///< 累计惩罚计数（端点+0.5，内部节点+1.0）
    bool     is_cooled_down = false;  ///< usage_count >= COOLDOWN_THRESHOLD 时置 true
    float    effective_degree = 0.0f; ///< 增量维护的有效度（邻边有效权重之和）
};

/// DFS 搜索配置（随 OG 规模动态设置）
struct DFSConfig {
    int max_depth         = 200;   ///< 路径最大节点数
    int max_nodes_visited = 10000; ///< 单次 DFS 访问节点预算
    int top_k_paths       = 3;     ///< 每个起点保留的候选路径数
};

/// 单条路径的结果
struct PathResult {
    std::vector<uint32_t> node_ids;      ///< 路径节点（蛋白 ID）
    std::vector<float>    edge_weights;  ///< 路径各边的原始权重
    float                 score  = 0.0f; ///< 路径得分（平均边权 × 长度奖励）
    int                   length = 0;    ///< 路径长度（节点数）
};

/// IPPS 对单个 OG 的完整输出
struct IPPSResult {
    std::vector<PathResult> paths;           ///< 所有挖掘到的路径，按 score 降序
    int         total_iterations = 0;        ///< 实际执行的迭代轮次
    std::string stop_reason;                 ///< 终止原因: min_length / score_plateau / all_cooled
};

// ─────────────────────────────────────────────
// IPPS 算法参数
// ─────────────────────────────────────────────

struct IPPSConfig {
    float penalty_step    = 0.4f;   ///< 线性衰减步长（提高到0.4f，加快网络退化，强制路径多样性）
    int   cooldown        = 2;      ///< 节点冷却阈值（降低到2，使用2次即完全排除）
    float alpha           = 2.0f;   ///< 路径评分长度指数
    int   top_k_starts    = 5;      ///< 每轮候选起点数
    int   min_length      = 3;      ///< 路径最小长度（节点数），低于此值终止
    int   stop_rounds     = 3;      ///< 连续无显著提升轮次数，触发终止
    float score_thresh    = 0.05f;  ///< Score 提升阈值（相对值）
    int   min_genomes     = 2;      ///< 路径最少跨越基因组数，低于此值丢弃
    float hgt_std_thresh  = 1.5f;   ///< HGT检测阈值系数：mean - N*std（默认1.5，即低于均值1.5个标准差）
    float min_score_ratio    = 0.0f;  ///< 多样性过滤：路径分数必须 ≥ 上一条 × 此值（0=关闭，靠 min_genomes 兜底防假路径）
    float max_path_similarity = 0.8f;  ///< 多样性过滤：Jaccard(path1, path2) < 此值才算拓扑不同
    DFSConfig dfs;
};

// ─────────────────────────────────────────────
// 核心类
// ─────────────────────────────────────────────

/**
 * @brief IPPS 路径挖掘引擎
 *
 * 在单个 OG 诱导子图上执行迭代惩罚路径搜索（Iterative Penalty Path Search）。
 * 每个 OG 独立构造一个 SSNPathManager 实例，线程安全。
 */
class SSNPathManager {
public:
    explicit SSNPathManager(const IPPSConfig& cfg);

    /**
     * @brief 构建邻接表
     * @param node_ids   OG 成员节点的全局 ID 列表
     * @param genome_ids 与 node_ids 一一对应的基因组 ID 列表
     * @param raw_edges  OG 诱导子图的无向边列表（IPPSRawEdge，两端节点均在 node_ids 中）
     * @param protein_ids 与 node_ids 一一对应的蛋白 ID 字符串列表（如 "genome_id|protein_number"）
     */
    void buildGraph(const std::vector<uint32_t>&   node_ids,
                    const std::vector<uint32_t>&   genome_ids,
                    const std::vector<IPPSRawEdge>& raw_edges,
                    const std::vector<std::string>& protein_ids = {});

    /**
     * @brief 执行迭代路径挖掘主循环
     * @return IPPSResult 包含所有挖掘到的路径及统计信息
     */
    IPPSResult run();

    /**
     * @brief 将结果追加写入 TSV 文件（线程安全由调用方保证互斥）
     * @param result  run() 的返回值
     * @param og_id   OG 编号字符串（如 "OG0000001"）
     * @param out     已打开的输出文件流
     */
    void exportTSV(const IPPSResult& result,
                   const std::string& og_id,
                   std::ostream& out) const;

private:
    // ── 内部方法 ──────────────────────────────

    /// 全量初始化所有节点的 effective_degree
    void initEffectiveDegrees();

    /// 预计算惩罚查找表 penalty_lookup_[cnt] = max(0, 1 - step * cnt)
    void buildPenaltyLookup();

    /// 查询有效权重（使用查找表，避免热路径中的浮点乘法）
    float getEffectiveWeight(uint32_t local_u, uint32_t local_v, float w) const;

    /// 计算路径得分：mean_w × length^(alpha-1)
    float scorePath(const std::vector<uint32_t>& path,
                    const std::vector<float>&    edge_weights) const;

    /// 从非冷却节点中按 effective_degree 选取前 k 个起点（局部 ID）
    std::vector<uint32_t> selectTopKStarts(int k) const;

    /**
     * @brief 受限 Top-K DFS
     * @param start         起点局部 ID
     * @param genome_visited 已访问的基因组 ID 集合（按引用，调用方负责回溯恢复）
     * @param node_visited   已访问的节点局部 ID 集合
     * @param current_path   当前路径（局部 ID）
     * @param current_edges  当前路径各边原始权重
     * @param candidates     输出：候选路径列表（按 score 降序，最多 top_k_paths 条）
     * @param nodes_visited  已访问节点计数（共享，用于预算控制）
     */
    void dfs(uint32_t               cur,
             std::vector<bool>&     genome_visited,
             std::vector<bool>&     node_visited,
             std::vector<uint32_t>& current_path,
             std::vector<float>&    current_edges,
             std::vector<std::pair<float,size_t>>& candidates,
             std::vector<std::vector<uint32_t>>&   path_pool,
             std::vector<std::vector<float>>&      edge_pool,
             int&                   nodes_visited,
             float&                global_best_score) const;

    /**
     * @brief 从指定起点贪心扩展一条哈密顿路径
     * @param start  起点局部 ID
     * @param alpha  当前边权重系数
     * @param beta   邻居潜力系数
     */
    PathResult greedyExtendFrom(uint32_t start, float alpha = 1.0f, float beta = 0.3f) const;

    /**
     * @brief 多起点贪心 + 2-opt 局部优化
     * @param alpha       当前边权重系数
     * @param beta        邻居潜力系数
     * @param max_restarts 最多尝试的起点数（默认取 top_k_starts）
     * @return 全局最优路径
     *
     * 从 top-K 个候选起点各跑一次贪心构造，对每条路径执行 2-opt 局部搜索，
     * 取所有结果中 score 最高的那条。
     */
    PathResult greedyMultiStart(float alpha = 1.0f, float beta = 0.3f, int max_restarts = -1) const;

    /// 按节点序列重新查邻接表重建边权重（2-opt 翻转后调用）
    std::vector<float> rebuildEdgeWeights(const std::vector<uint32_t>& path) const;

    /**
     * @brief 2-opt 局部搜索：反复尝试路径上任意两节点之间的翻转
     * @param path 初始路径（通常来自贪心构造）
     * @return 局部最优路径
     *
     * 对路径中任意 i < j，尝试反转 [i+1, j] 段。
     * 若新路径 score 更高则接受，最多迭代 50 轮。
     */
    PathResult twoOptImprove(PathResult path) const;

    /// 应用惩罚：端点 +0.5，内部节点 +1.0；增量更新受影响节点的 effective_degree
    void applyPenalty(const std::vector<uint32_t>& path);

    /// 重新计算单个节点的 effective_degree
    void recomputeEffectiveDegree(uint32_t local_id);

    /**
     * @brief 生成路径去重 key（基于节点集合排序，不区分顺序）
     *
     * 对于 dense graph（如 OG1175 的近完全图），不同 DFS 顺序会找到
     * 节点集合完全相同但遍历顺序不同的"不同"路径。这些路径在节点集合层面
     * 是等价的（生物学意义相同：同一组直系同源基因），因此需要按集合去重。
     *
     * 实现：对节点 ID 排序后拼接为字符串，确保不同顺序产生相同 key。
     *
     * @param node_ids 路径节点 ID（可使用 LOCAL 或 GLOBAL ID，但建议统一）
     * @return 去重 key 字符串（空 path 返回空串）
     */
    std::string makePathKey(const std::vector<uint32_t>& node_ids) const;

    /// HGT 候选检测（严格版）：首尾相连形成环，节点必须与左右两个邻居的边都异常
    /// @param std_multiplier 阈值系数，默认使用 cfg_.hgt_std_thresh（mean - N*std）
    std::vector<bool> detectHGTStrict(const std::vector<uint32_t>& node_ids,
                                       const std::vector<float>& edge_weights,
                                       float std_multiplier = -1.0f) const;

    /// 计算两条路径节点集合的 Jaccard 相似度（用于多样性过滤）
    /// @return Jaccard 系数 ∈ [0, 1]
    static float jaccardSimilarity(const std::vector<uint32_t>& a,
                                   const std::vector<uint32_t>& b);

    // ── 数据成员 ──────────────────────────────

    IPPSConfig cfg_;

    /// 局部 ID → IPPSNode（局部 ID 从 0 连续编号）
    std::vector<IPPSNode>              nodes_;
    /// 局部 ID → 邻接边列表（按 original_weight 降序预排序）
    std::vector<std::vector<IPPSEdge>> adj_;
    /// 全局节点 ID → 局部 ID 的映射
    std::unordered_map<uint32_t, uint32_t> global_to_local_;

    /// 惩罚查找表：penalty_lookup_[cnt] = max(0, 1 - step * cnt)
    std::vector<float> penalty_lookup_;

    /// genome_id → 局部 genome 索引（用于 vector<bool> 快速查找）
    std::unordered_map<uint32_t, uint32_t> genome_to_local_;
    uint32_t num_genomes_ = 0;

    /// 边权重哈希表：(u << 32 | v) → original_weight，用于 O(1) 边查找
    std::unordered_map<uint64_t, float> edge_weight_lookup_;

    /// 全图最大边权重（DFS 乐观下界剪枝用）
    float max_edge_weight_ = 0.0f;

    /// 全局节点 ID → 蛋白 ID 字符串（用于 exportTSV 输出）
    std::unordered_map<uint32_t, std::string> global_to_protein_id_;

};

}  // namespace kmer

#endif // PARAMCL_IPPS_ENGINE_H
