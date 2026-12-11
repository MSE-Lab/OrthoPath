use foldhash::{HashMap, HashMapExt};

use crate::graph::align::{BLOSUM62_LAMBDA_F64, BLOSUM62_LN_K_F64, passes_pairwise_evalue};
use crate::types::{
    AlignedEdge, ComponentEdge, ComponentGraph, ProteomeSet, SpeciesDistanceMatrix, UnionFind,
};

/// BLOSUM62 diagonal self-match scores indexed by ASCII byte.
const B62_DIAG: [f64; 256] = {
    let entries: [(u8, f64); 20] = [
        (b'A', 4.0),
        (b'R', 5.0),
        (b'N', 6.0),
        (b'D', 6.0),
        (b'C', 9.0),
        (b'Q', 5.0),
        (b'E', 5.0),
        (b'G', 6.0),
        (b'H', 8.0),
        (b'I', 4.0),
        (b'L', 4.0),
        (b'K', 5.0),
        (b'M', 5.0),
        (b'F', 6.0),
        (b'P', 7.0),
        (b'S', 4.0),
        (b'T', 5.0),
        (b'W', 11.0),
        (b'Y', 7.0),
        (b'V', 4.0),
    ];
    let mut lut = [0.0f64; 256];
    let mut i = 0;
    while i < entries.len() {
        lut[entries[i].0 as usize] = entries[i].1;
        i += 1;
    }
    lut
};

#[derive(Debug, Clone, Copy)]
pub struct NormParams {
    pub is_kmer_only: bool,
    /// Intrinsic pairwise Karlin-Altschul E-value cutoff (`L_u * L_v * 2^{-B_uv} <= max_pair_evalue`).
    pub max_pair_evalue: f64,
    pub min_max_cov: f32,
    pub min_norm_weight: f32,
}

impl Default for NormParams {
    fn default() -> Self {
        Self {
            is_kmer_only: false,
            max_pair_evalue: 1e-8,
            min_max_cov: 0.35,
            min_norm_weight: 0.15,
        }
    }
}

fn median_f32(vals: &mut [f32]) -> f32 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

/// Anchor-free BLOSUM62 self-alignment bitscore/length medians per species.
/// Precomputed before `seq_buf` is released so species distances stay invariant without
/// keeping raw sequences resident through component construction.
pub fn compute_self_medians(proteomes: &ProteomeSet) -> Vec<f32> {
    let n_sp = proteomes.num_species();
    if proteomes.seq_buf.is_empty() {
        return Vec::new();
    }
    let mut per_sp: Vec<Vec<f32>> = vec![Vec::new(); n_sp];
    for pid in 0..proteomes.num_proteins() {
        let seq = proteomes.seq(pid as u32);
        if seq.is_empty() {
            continue;
        }
        let raw_sw: f64 = seq.iter().map(|&b| B62_DIAG[b as usize]).sum();
        let bits = (BLOSUM62_LAMBDA_F64 * raw_sw - BLOSUM62_LN_K_F64) / std::f64::consts::LN_2;
        per_sp[proteomes.species_of(pid as u32) as usize].push((bits / seq.len() as f64) as f32);
    }
    per_sp.iter_mut().map(|v| median_f32(v)).collect()
}

/// Extract length- and dual-coverage-normalized raw scores `s_uv` from aligned edges.
pub fn extract_raw_edges(
    proteomes: &ProteomeSet,
    aligned_edges: &[AlignedEdge],
    params: &NormParams,
) -> Vec<(u32, u32, f32)> {
    let mut raw_edges: Vec<(u32, u32, f32)> = Vec::with_capacity(aligned_edges.len());
    for e in aligned_edges {
        if e.u == e.v {
            continue;
        }
        let (u, v) = if e.u < e.v { (e.u, e.v) } else { (e.v, e.u) };
        let val = if params.is_kmer_only {
            e.score
        } else {
            let min_cov = e.cov_u.min(e.cov_v);
            let max_cov = e.cov_u.max(e.cov_v);
            if max_cov < params.min_max_cov {
                continue;
            }
            let lu_len = proteomes.seq_len(u).max(1);
            let lv_len = proteomes.seq_len(v).max(1);
            if !passes_pairwise_evalue(
                e.score,
                lu_len as usize,
                lv_len as usize,
                params.max_pair_evalue,
            ) {
                continue;
            }
            let lu = lu_len as f64;
            let lv = lv_len as f64;
            let s = (e.score as f64 / (lu * lv).sqrt()) * (min_cov as f64).max(1e-6).sqrt();
            s as f32
        };
        if val > 0.0 && val.is_finite() {
            raw_edges.push((u, v, val));
        }
    }
    raw_edges
}

/// Stage 1a + 1b:
/// 1. Length- and dual-coverage normalization (`s_uv = (score / sqrt(Lu*Lv)) * sqrt(min_cov)`),
///    or raw Jaccard when `is_kmer_only == true`.
/// 2. Species-pair RBH medians `M_AB`, normalized weights `w_uv`, and species distances `d(A, B)`.
/// 3. Filter `w_uv >= min_norm_weight`, partition into connected components via `UnionFind`,
///    and build cache-friendly local CSR `ComponentGraph` instances.
pub fn build_components(
    proteomes: &ProteomeSet,
    aligned_edges: &[AlignedEdge],
    params: &NormParams,
) -> (SpeciesDistanceMatrix, Vec<ComponentGraph>) {
    let self_raw = if !params.is_kmer_only {
        compute_self_medians(proteomes)
    } else {
        Vec::new()
    };
    let raw_edges = extract_raw_edges(proteomes, aligned_edges, params);
    build_components_from_raw(proteomes, raw_edges, &self_raw, params)
}

/// Return the symmetric species matrix and one positive median per observed pair.
fn reciprocal_best_medians(
    proteomes: &ProteomeSet,
    raw_edges: &[(u32, u32, f32)],
) -> (Vec<f32>, Vec<f32>) {
    let n_sp = proteomes.num_species();
    // Group edge indices by unordered species pair, preserving input order for ties.
    let mut bins = vec![Vec::<u32>::new(); n_sp * n_sp.saturating_sub(1) / 2];
    for (index, &(u, v, _)) in raw_edges.iter().enumerate() {
        let su = proteomes.species_of(u) as usize;
        let sv = proteomes.species_of(v) as usize;
        if su != sv {
            let high = su.max(sv);
            bins[high * (high - 1) / 2 + su.min(sv)]
                .push(u32::try_from(index).expect("edge count exceeds u32::MAX"));
        }
    }

    let mut rbh_medians = vec![0.0f32; n_sp * n_sp];
    let mut all_meds = Vec::new();
    let mut best = vec![u32::MAX; proteomes.num_proteins()];
    let mut scores = Vec::new();
    for b in 1..n_sp {
        for a in 0..b {
            let indices = &bins[b * (b - 1) / 2 + a];
            if indices.is_empty() {
                continue;
            }
            for &idx_u32 in indices {
                let (u, v, score) = raw_edges[idx_u32 as usize];
                for node in [u, v] {
                    let slot = &mut best[node as usize];
                    if *slot == u32::MAX || score > raw_edges[*slot as usize].2 {
                        *slot = idx_u32;
                    }
                }
            }
            scores.clear();
            for &idx_u32 in indices {
                let (u, v, score) = raw_edges[idx_u32 as usize];
                if best[u as usize] == idx_u32 && best[v as usize] == idx_u32 {
                    scores.push(score);
                }
            }
            for &idx_u32 in indices {
                let (u, v, _) = raw_edges[idx_u32 as usize];
                best[u as usize] = u32::MAX;
                best[v as usize] = u32::MAX;
            }
            let m = median_f32(&mut scores);
            if m > 1e-9 {
                rbh_medians[a * n_sp + b] = m;
                rbh_medians[b * n_sp + a] = m;
                all_meds.push(m);
            }
        }
    }
    (rbh_medians, all_meds)
}

/// Low-memory component builder consuming `raw_edges` after `AlignedEdge` and `seq_buf` are freed.
pub fn build_components_from_raw(
    proteomes: &ProteomeSet,
    raw_edges: Vec<(u32, u32, f32)>,
    self_raw: &[f32],
    params: &NormParams,
) -> (SpeciesDistanceMatrix, Vec<ComponentGraph>) {
    let n_prot = proteomes.num_proteins();
    let n_sp = proteomes.num_species();

    let (rbh_medians, mut all_meds) = reciprocal_best_medians(proteomes, &raw_edges);
    let global_med = if all_meds.is_empty() {
        1.0
    } else {
        median_f32(&mut all_meds)
    };
    let max_med = all_meds.iter().copied().fold(0.0f32, f32::max).max(1e-9);

    let self_meds: Vec<f32> = if !params.is_kmer_only && self_raw.len() == n_sp {
        self_raw.iter().map(|&v| v.max(max_med)).collect()
    } else {
        vec![max_med; n_sp]
    };

    let mut dist = vec![f32::INFINITY; n_sp * n_sp];
    let mut max_med_for_sp = vec![global_med; n_sp];
    let mut max_obs_dist = 0.0f32;
    for a in 0..n_sp {
        dist[a * n_sp + a] = 0.0;
        let mut best_m = 0.0f32;
        for b in 0..n_sp {
            if a == b {
                continue;
            }
            let m = rbh_medians[a * n_sp + b];
            if m > 0.0 {
                let denom = (self_meds[a] * self_meds[b]).sqrt().max(1e-9);
                let d = (-((m / denom).max(1e-6)).ln()).max(0.0);
                dist[a * n_sp + b] = d;
                max_obs_dist = max_obs_dist.max(d);
                if m > best_m {
                    best_m = m;
                }
            }
        }
        if best_m > 0.0 {
            max_med_for_sp[a] = best_m;
        }
    }

    // Impute unobserved species pairs (zero RBH) via shortest-path metric closure so missing
    // ultra-distant pairs never fall back to a distance smaller than observed pairs.
    if dist.iter().any(|d| !d.is_finite()) {
        let mut closed = dist.clone();
        for k in 0..n_sp {
            for i in 0..n_sp {
                let dik = closed[i * n_sp + k];
                if !dik.is_finite() {
                    continue;
                }
                for j in 0..n_sp {
                    let cand = dik + closed[k * n_sp + j];
                    if cand < closed[i * n_sp + j] {
                        closed[i * n_sp + j] = cand;
                    }
                }
            }
        }
        let fallback = if max_obs_dist > 0.0 {
            max_obs_dist
        } else {
            1.0
        };
        for (slot, &d) in dist.iter_mut().zip(&closed) {
            if !slot.is_finite() {
                *slot = if d.is_finite() { d } else { fallback };
            }
        }
    }

    let sp_dist = SpeciesDistanceMatrix {
        num_species: n_sp,
        dist,
        rbh_medians,
    };

    // Both passes must use exactly the same threshold and fallback for missing RBHs.
    // Intra-species paralogs normalize by the nearest-neighbor RBH median M_{A,B*}.
    let weight = |u, v, score: f32| {
        let a = proteomes.species_of(u) as usize;
        let b = proteomes.species_of(v) as usize;
        let denominator = if a == b {
            max_med_for_sp[a]
        } else {
            let median = sp_dist.rbh_medians[a * n_sp + b];
            if median > 0.0 { median } else { global_med }
        };
        score / denominator
    };

    let mut uf = UnionFind::new(n_prot);
    let mut has_incident = vec![false; n_prot];
    for &(u, v, raw_s) in &raw_edges {
        let w = weight(u, v, raw_s);
        if w >= params.min_norm_weight {
            uf.union(u as usize, v as usize);
            has_incident[u as usize] = true;
            has_incident[v as usize] = true;
        }
    }

    // Group nodes & edges by component root.
    let mut root_to_cid: HashMap<usize, usize> = HashMap::new();
    let mut comp_nodes: Vec<Vec<u32>> = Vec::new();
    let mut global_to_local = vec![u32::MAX; n_prot];
    for pid in 0..n_prot {
        if !has_incident[pid] {
            continue;
        }
        let root = uf.find(pid);
        let cid = *root_to_cid.entry(root).or_insert_with(|| {
            let id = comp_nodes.len();
            comp_nodes.push(Vec::new());
            id
        });
        global_to_local[pid] = comp_nodes[cid].len() as u32;
        comp_nodes[cid].push(pid as u32);
    }
    drop(has_incident);

    let mut comp_edges: Vec<Vec<ComponentEdge>> = vec![Vec::new(); comp_nodes.len()];
    for (u, v, raw_s) in raw_edges {
        let w = weight(u, v, raw_s);
        if w < params.min_norm_weight {
            continue;
        }
        let cid = root_to_cid[&uf.find(u as usize)];
        comp_edges[cid].push(ComponentEdge {
            u: global_to_local[u as usize],
            v: global_to_local[v as usize],
            raw_score: raw_s,
            norm_weight: w,
        });
    }
    drop(uf);
    drop(root_to_cid);
    drop(global_to_local);

    let mut components = Vec::with_capacity(comp_nodes.len());
    for (nodes, edges) in comp_nodes.into_iter().zip(comp_edges) {
        if nodes.len() < 2 || edges.is_empty() {
            continue;
        }
        let species = nodes.iter().map(|&id| proteomes.species_of(id)).collect();
        components.push(ComponentGraph::from_edges(nodes, species, edges));
    }

    // Sort larger components first for optimal rayon work-stealing load balance.
    components.sort_unstable_by_key(|c| std::cmp::Reverse(c.num_nodes()));
    (sp_dist, components)
}

#[cfg(test)]
mod tests {
    use super::*;
    use compact_str::CompactString;

    #[test]
    fn unobserved_species_pair_uses_metric_closure_and_intra_uses_nearest_median() {
        // Three species: A-B (score 1.0), B-C (score 0.5), A-C unobserved (0 RBH).
        // Self medians all 2.0 => d(A,B) = ln(2), d(B,C) = ln(4), so missing d(A,C) = ln(2) + ln(4).
        let proteomes = ProteomeSet {
            species_names: vec!["A".into(), "B".into(), "C".into()],
            protein_names: vec![
                CompactString::new("a1"),
                CompactString::new("a2"),
                CompactString::new("b1"),
                CompactString::new("c1"),
            ],
            protein_species: vec![0, 0, 1, 2],
            seq_buf: Vec::new(),
            seq_offsets: vec![0; 5],
        };
        let raw_edges = vec![
            (0, 1, 1.0_f32), // intra-species A paralog
            (0, 2, 1.0_f32), // A-B RBH
            (2, 3, 0.5_f32), // B-C RBH
        ];
        let self_raw = vec![2.0_f32, 2.0, 2.0];
        let (sp_dist, comps) =
            build_components_from_raw(&proteomes, raw_edges, &self_raw, &NormParams::default());

        let expected_ac = (2.0_f32).ln() + (4.0_f32).ln();
        assert!((sp_dist.get(0, 2) - expected_ac).abs() < 1e-5);
        assert_eq!(comps.len(), 1);
        let e01 = comps[0].find_edge(0, 1).expect("intra-species edge");
        // Nearest-neighbor RBH median for A: M_AB = 1.0.
        let expected_w = 1.0_f32;
        assert!((comps[0].edges[e01].norm_weight - expected_w).abs() < 1e-5);
    }
}
