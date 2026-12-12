use rayon::prelude::*;

use crate::types::{ComponentEdge, ComponentGraph, SpeciesDistanceMatrix, SpeciesId};

#[derive(Debug, Clone, Copy)]
pub struct WitnessParams {
    /// Four-point witness relative margin tolerance (`1 + delta`).
    pub delta: f32,
    /// Exponential decay rate per independent witness clade (`exp(-lambda * N_eff)`).
    pub lambda: f32,
    /// Single-copy outgroup convergence symmetry and reverse-dominance threshold.
    pub alpha: f32,
    /// Disable post-root outgroup protection and penalize all witnessed duplications.
    pub strict_pairwise: bool,
    /// Unified depth-tier fraction for shallow-clade protection and peer-outgroup override.
    pub root_floor: f32,
    /// Attenuation factor applied to `lambda` when all witnesses lie below `root_floor * d_root`.
    pub shallow_scale: f32,
}

impl Default for WitnessParams {
    fn default() -> Self {
        Self {
            delta: 0.08,
            lambda: 3.0,
            alpha: 0.70,
            strict_pairwise: false,
            root_floor: 0.75,
            shallow_scale: 0.15,
        }
    }
}

/// Precompute global root depth `d_root(ga, gb)` for every local species pair in O(ns^2 * total_sp).
fn precompute_root_depth(local_spp: &[SpeciesId], sp_dist: &SpeciesDistanceMatrix) -> Vec<f32> {
    let ns = local_spp.len();
    let total_sp = sp_dist.num_species;
    let mut root_depth = vec![0.0f32; ns * ns];
    for a in 0..ns {
        let ga = local_spp[a];
        for b in a..ns {
            let gb = local_spp[b];
            let mut mx = 0.0f32;
            for c in 0..total_sp {
                let gc = c as SpeciesId;
                if gc == ga || gc == gb {
                    continue;
                }
                let d = sp_dist.get(ga, gc).min(sp_dist.get(gb, gc));
                if d > mx {
                    mx = d;
                }
            }
            root_depth[a * ns + b] = mx;
            root_depth[b * ns + a] = mx;
        }
    }
    root_depth
}

/// Phylogenetic effective independent clade count (Leinster-Cobbold, 2012) computed directly
/// from the species distance matrix via the exponential similarity kernel `exp(-d / (d_max / 2))`.
fn effective_clade_count(
    spp: &[usize],
    local_spp: &[SpeciesId],
    sp_dist: &SpeciesDistanceMatrix,
    d_max: f32,
) -> f32 {
    if spp.len() <= 1 || d_max <= 1e-9 {
        return spp.len() as f32;
    }
    let scale = (0.5 * d_max).max(1e-6);
    spp.iter()
        .map(|&i| {
            let gi = local_spp[i];
            let denom: f32 = spp
                .iter()
                .map(|&j| (-sp_dist.get(gi, local_spp[j]) / scale).exp())
                .sum();
            1.0 / denom.max(1e-6)
        })
        .sum()
}

struct WitnessCtx<'a> {
    comp: &'a ComponentGraph,
    sp_dist: &'a SpeciesDistanceMatrix,
    params: &'a WitnessParams,
    local_spp: Vec<SpeciesId>,
    node_lsp: Vec<usize>,
    best_w: Vec<f32>,
    best_node: Vec<u32>,
    covered: Vec<Vec<SpeciesId>>,
    root_depth: Vec<f32>,
    d_max: f32,
    fac: f32,
}

impl<'a> WitnessCtx<'a> {
    #[inline]
    fn ns(&self) -> usize {
        self.local_spp.len()
    }

    #[inline]
    fn get_w(&self, a: u32, b: u32) -> f32 {
        self.comp
            .find_edge(a, b)
            .map(|ei| self.comp.edges[ei].norm_weight)
            .unwrap_or(0.0)
    }

    /// Collect normalized 4-point duplication witnesses `(local_species, depth)`.
    fn collect_witnesses(
        &self,
        e: &ComponentEdge,
        su: usize,
        sv: usize,
        witnesses: &mut Vec<(usize, f32)>,
    ) {
        let ns = self.ns();
        let (u, v) = (e.u, e.v);
        let (lu, lv) = (u as usize, v as usize);
        let (gsu, gsv) = (self.local_spp[su], self.local_spp[sv]);
        let wuv = e.norm_weight;

        witnesses.clear();
        let candidates = if self.covered[lu].len() <= self.covered[lv].len() {
            &self.covered[lu]
        } else {
            &self.covered[lv]
        };

        for &species in candidates {
            let lc = species as usize;
            if lc == su || lc == sv {
                continue;
            }
            let c1 = self.best_node[lu * ns + lc];
            let c2 = self.best_node[lv * ns + lc];
            if c1 == u32::MAX || c2 == u32::MAX || c1 == c2 {
                continue;
            }
            let wu1 = self.best_w[lu * ns + lc];
            let wv2 = self.best_w[lv * ns + lc];
            if su != sv && !(wu1 > self.fac * wuv && wv2 > self.fac * wuv) {
                continue;
            }
            let wu2 = self.get_w(u, c2);
            let wv1 = self.get_w(v, c1);
            if !(wu1 > self.fac * wu2 && wv2 > self.fac * wv1) {
                continue;
            }
            let gsc = self.local_spp[lc];
            let depth = self.sp_dist.get(gsu, gsc).min(self.sp_dist.get(gsv, gsc));
            witnesses.push((lc, depth));
        }
    }

    /// Collect single-copy outgroup convergence depths supporting a post-root duplication.
    fn collect_single_copy_outgroups(
        &self,
        e: &ComponentEdge,
        su: usize,
        sv: usize,
        same_depths: &mut Vec<f32>,
    ) {
        let ns = self.ns();
        let (u, v) = (e.u, e.v);
        let (lu, lv) = (u as usize, v as usize);
        let (gsu, gsv) = (self.local_spp[su], self.local_spp[sv]);
        let alpha = self.params.alpha;

        same_depths.clear();
        for lo in 0..ns {
            if lo == su || lo == sv {
                continue;
            }
            let o1 = self.best_node[lu * ns + lo];
            let o2 = self.best_node[lv * ns + lo];
            if o1 == u32::MAX || o1 != o2 {
                continue;
            }
            let o = o1;
            let wuo = self.best_w[lu * ns + lo];
            let wvo = self.best_w[lv * ns + lo];
            if wuo.min(wvo) < alpha * wuo.max(wvo) {
                continue;
            }
            let bo_u = self.best_w[o as usize * ns + su];
            let bo_v = self.best_w[o as usize * ns + sv];
            if wuo < alpha * bo_u || wvo < alpha * bo_v {
                continue;
            }
            let gso = self.local_spp[lo];
            let d = self.sp_dist.get(gsu, gso).min(self.sp_dist.get(gsv, gso));
            same_depths.push(d);
        }
    }

    fn eval_edge(
        &self,
        e: &ComponentEdge,
        witnesses: &mut Vec<(usize, f32)>,
        same_depths: &mut Vec<f32>,
        active_spp: &mut Vec<usize>,
    ) -> f32 {
        let su = self.node_lsp[e.u as usize];
        let sv = self.node_lsp[e.v as usize];
        let wuv = e.norm_weight;

        self.collect_witnesses(e, su, sv, witnesses);
        if witnesses.is_empty() {
            return wuv;
        }

        active_spp.clear();
        let lambda = if self.params.strict_pairwise {
            active_spp.extend(witnesses.iter().map(|&(s, _)| s));
            self.params.lambda
        } else {
            // Soft Root-Depth Floor: duplications witnessed only inside shallow subclades
            // (max d_wit < root_floor * d_root) receive attenuated decay to protect clade-specific
            // WGD when deep outgroups are absent from the component.
            let mut lambda = self.params.lambda;
            if self.params.root_floor > 0.0 {
                let dr = self.root_depth[su * self.ns() + sv];
                let max_wit = witnesses.iter().map(|&(_, d)| d).fold(0.0f32, f32::max);
                if dr > 0.0 && max_wit < self.params.root_floor * dr {
                    if self.params.shallow_scale <= 0.0 {
                        return wuv;
                    }
                    lambda *= self.params.shallow_scale;
                }
            }

            self.collect_single_copy_outgroups(e, su, sv, same_depths);
            let d_same = same_depths.iter().copied().fold(-1.0f32, f32::max);

            // Same-depth peer-outgroup override: when at least as many peer/deep species witness
            // a duplication as support single-copy convergence, a single lost paralog cannot veto.
            let peer_override = self.params.root_floor > 0.0 && d_same > 0.0 && {
                let cutoff = d_same * self.params.root_floor;
                let n_wit = witnesses.iter().filter(|&&(_, d)| d >= cutoff).count();
                let n_out = same_depths.iter().filter(|&&d| d >= cutoff).count();
                n_wit > 0 && n_wit >= n_out
            };

            active_spp.extend(
                witnesses
                    .iter()
                    .filter(|&&(_, d)| peer_override || d > d_same)
                    .map(|&(s, _)| s),
            );
            lambda
        };

        if active_spp.is_empty() {
            return wuv;
        }
        let n_eff = effective_clade_count(active_spp, &self.local_spp, self.sp_dist, self.d_max);
        wuv * (-lambda * n_eff).exp()
    }
}

/// Stage 1c: Tree-free Pre-Root 4-Point Witness edge reweighting.
///
/// Combines:
/// - Normalized 4-point duplication witnesses across multi-copy species,
/// - Leinster-Cobbold (2012) phylogenetic effective clade count `N_eff(W)` exponential decay,
/// - Single-copy outgroup protection for post-root duplications (e.g., 2R / yeast WGD),
/// - Same-depth peer-outgroup override and soft root-depth floor.
///
/// Returns a vector of cleaned edge weights aligned 1-to-1 with `comp.edges`.
pub fn reweight_edges(
    comp: &ComponentGraph,
    sp_dist: &SpeciesDistanceMatrix,
    params: &WitnessParams,
) -> Vec<f32> {
    let cn = comp.num_nodes();
    let ce = comp.num_edges();
    if ce == 0 {
        return Vec::new();
    }

    // Map global SpeciesId present in this component to compact local species index `0..ns`.
    let mut local_spp: Vec<SpeciesId> = comp.species.clone();
    local_spp.sort_unstable();
    local_spp.dedup();
    let ns = local_spp.len();

    let mut sp_counts = vec![0usize; ns];
    let mut node_lsp = vec![0usize; cn];
    for (u, slot) in node_lsp.iter_mut().enumerate() {
        let lsp = local_spp
            .binary_search(&comp.species[u])
            .expect("node species must exist in local_spp");
        *slot = lsp;
        sp_counts[lsp] += 1;
    }

    let multi_spp: Vec<usize> = (0..ns).filter(|&s| sp_counts[s] >= 2).collect();
    if multi_spp.is_empty() {
        return comp.edges.iter().map(|e| e.norm_weight).collect();
    }

    // Dense L1-friendly best-hit table: `best_w[u * ns + s]` and `best_node[u * ns + s]`.
    let mut best_w = vec![0.0f32; cn * ns];
    let mut best_node = vec![u32::MAX; cn * ns];
    for e in &comp.edges {
        let u = e.u as usize;
        let v = e.v as usize;
        let su = node_lsp[u];
        let sv = node_lsp[v];
        if su == sv {
            continue;
        }
        let w = e.norm_weight;
        if w > best_w[u * ns + sv] {
            best_w[u * ns + sv] = w;
            best_node[u * ns + sv] = e.v;
        }
        if w > best_w[v * ns + su] {
            best_w[v * ns + su] = w;
            best_node[v * ns + su] = e.u;
        }
    }

    // Keep species order so witness depths and floating-point reductions stay deterministic.
    let covered: Vec<Vec<SpeciesId>> = best_node
        .chunks_exact(ns)
        .map(|row| {
            multi_spp
                .iter()
                .copied()
                .filter(|&s| row[s] != u32::MAX)
                .map(|s| s as SpeciesId)
                .collect()
        })
        .collect();

    let d_max = sp_dist.dist.iter().copied().fold(0.0f32, f32::max);
    let root_depth = if params.root_floor > 0.0 {
        precompute_root_depth(&local_spp, sp_dist)
    } else {
        vec![0.0f32; ns * ns]
    };

    let ctx = WitnessCtx {
        comp,
        sp_dist,
        params,
        local_spp,
        node_lsp,
        best_w,
        best_node,
        covered,
        root_depth,
        d_max,
        fac: 1.0 + params.delta,
    };

    if ce >= 8192 {
        comp.edges
            .par_iter()
            .map_init(
                || (Vec::new(), Vec::new(), Vec::new()),
                |(wd, sd, act), e| ctx.eval_edge(e, wd, sd, act),
            )
            .collect()
    } else {
        let mut out_w = Vec::with_capacity(ce);
        let (mut witnesses, mut same_depths, mut active) = (Vec::new(), Vec::new(), Vec::new());
        for e in &comp.edges {
            out_w.push(ctx.eval_edge(e, &mut witnesses, &mut same_depths, &mut active));
        }
        out_w
    }
}
