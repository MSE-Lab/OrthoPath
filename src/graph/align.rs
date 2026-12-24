use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use foldhash::{HashMap, HashMapExt, HashSet, HashSetExt};
use indicatif::ProgressBar;
use libparasail_sys::{
    parasail_matrix_lookup, parasail_matrix_t, parasail_profile_create_16, parasail_profile_free,
    parasail_profile_t, parasail_result_free, parasail_result_is_saturated, parasail_sw_scan_32,
    parasail_sw_scan_profile_16, parasail_sw_striped_32, parasail_sw_striped_profile_16,
};
use rayon::prelude::*;

use crate::graph::kmer::CandidateCsr;
use crate::types::{AlignedEdge, CandidatePair, ProteinId, ProteomeSet, UnionFind};

/// Standard NCBI BLOSUM62 Karlin-Altschul constants for BLAST default gap 11/1 (`blast_stat.c`).
/// Parasail (and the GPU kernels) charge `open + (g - 1) * extend`, so `gap_open=12, gap_extend=1`
/// charges 12 for a length-1 gap, strictly matching NCBI BLAST's `11/1` (`11 + g * 1`) scheme.
pub(crate) const BLOSUM62_LAMBDA_F64: f64 = 0.267;
pub(crate) const BLOSUM62_LN_K_F64: f64 = -3.194_183_268_398_277; // ln(0.041)
const BLOSUM62_LAMBDA: f32 = BLOSUM62_LAMBDA_F64 as f32;
const BLOSUM62_LN_K: f32 = BLOSUM62_LN_K_F64 as f32;
const LN_2: f32 = std::f32::consts::LN_2;

/// SIMD Smith-Waterman DP layout selection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SwKernel {
    /// Daily's prefix-scan kernel (faster on high-scoring homologs).
    Scan,
    /// Farrar's striped kernel (faster on low-scoring rescue screens).
    Striped,
}

/// Immutable static built-in parasail scoring matrix pointer (thread-safe to share).
#[derive(Clone, Copy)]
struct StaticMatrix(*const parasail_matrix_t);
unsafe impl Send for StaticMatrix {}
unsafe impl Sync for StaticMatrix {}

impl StaticMatrix {
    fn blosum62() -> Self {
        let ptr = unsafe { parasail_matrix_lookup(c"blosum62".as_ptr()) };
        assert!(
            !ptr.is_null(),
            "built-in parasail blosum62 matrix must exist"
        );
        Self(ptr)
    }
}

/// Keep the query alive for the profile and for the rare 32-bit retry.
struct RawProfile<'a> {
    ptr: *mut parasail_profile_t,
    query: &'a [u8],
    matrix: StaticMatrix,
}

impl<'a> RawProfile<'a> {
    fn create(query: &'a [u8], matrix: StaticMatrix) -> Option<Self> {
        let len = i32::try_from(query.len()).ok()?;
        if len == 0 {
            return None;
        }
        let ptr = unsafe { parasail_profile_create_16(query.as_ptr().cast(), len, matrix.0) };
        if ptr.is_null() {
            return None;
        }
        Some(Self { ptr, query, matrix })
    }

    /// Return the score and exclusive endpoints for either pass.
    fn align(
        &self,
        target: &[u8],
        params: &AlignParams,
        kernel: SwKernel,
    ) -> Option<(i32, usize, usize)> {
        let len = i32::try_from(target.len()).ok()?;
        if len == 0 {
            return None;
        }
        let (open, extend) = (params.gap_open, params.gap_extend);
        let t = target.as_ptr().cast();
        // SAFETY: Both slices outlive these calls. Each result is freed before retry or return.
        unsafe {
            let mut res = match kernel {
                SwKernel::Scan => parasail_sw_scan_profile_16(self.ptr, t, len, open, extend),
                SwKernel::Striped => parasail_sw_striped_profile_16(self.ptr, t, len, open, extend),
            };
            if !res.is_null() && parasail_result_is_saturated(res) != 0 {
                parasail_result_free(res);
                res = match kernel {
                    SwKernel::Scan => parasail_sw_scan_32(
                        self.query.as_ptr().cast(),
                        self.query.len() as i32,
                        t,
                        len,
                        open,
                        extend,
                        self.matrix.0,
                    ),
                    SwKernel::Striped => parasail_sw_striped_32(
                        self.query.as_ptr().cast(),
                        self.query.len() as i32,
                        t,
                        len,
                        open,
                        extend,
                        self.matrix.0,
                    ),
                };
            }
            let hit = res.as_ref()?;
            let score = hit.score;
            let q_end = (hit.end_query.max(0) as usize + 1).min(self.query.len());
            let t_end = (hit.end_ref.max(0) as usize + 1).min(target.len());
            parasail_result_free(res);
            Some((score, q_end, t_end))
        }
    }
}

impl Drop for RawProfile<'_> {
    fn drop(&mut self) {
        unsafe { parasail_profile_free(self.ptr) }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct AlignParams {
    pub gap_open: i32,
    pub gap_extend: i32,
    /// Intrinsic pairwise Karlin-Altschul E-value cutoff (`L_u * L_v * 2^{-B_uv} <= max_pair_evalue`).
    pub max_pair_evalue: f64,
    pub min_max_cov: f32,
    /// Full all-pairs SW rescue for components with `size <= rescue_max` (0 disables rescue).
    /// Components with `size > rescue_max` automatically fall back to bounded 2-hop neighbor rescue.
    pub rescue_max: usize,
    /// Max top neighbors per hub used in 2-hop rescue for huge components (`size > rescue_max`).
    pub two_hop_top_k: usize,
    /// Use optional `wgpu` GPU backend for SW refinement when available.
    pub use_gpu: bool,
}

impl Default for AlignParams {
    fn default() -> Self {
        Self {
            // Parasail/GPU charge `open + (g - 1) * extend`; 12/1 equals NCBI BLAST default 11/1.
            gap_open: 12,
            gap_extend: 1,
            max_pair_evalue: 1e-8,
            min_max_cov: 0.35,
            rescue_max: 300,
            two_hop_top_k: 40,
            use_gpu: false,
        }
    }
}

/// Pairwise Karlin-Altschul significance check (`L_u * L_v * 2^{-B_uv} <= max_pair_evalue`).
#[inline]
pub(crate) fn passes_pairwise_evalue(
    bitscore: f32,
    lu: usize,
    lv: usize,
    max_pair_evalue: f64,
) -> bool {
    let b_min = (((lu.max(1) as f64) * (lv.max(1) as f64)) / max_pair_evalue).log2();
    (bitscore as f64) >= b_min
}

#[inline]
pub fn sw_score_to_bitscore(sw_score: i32) -> f32 {
    if sw_score <= 0 {
        return 0.0;
    }
    (BLOSUM62_LAMBDA * sw_score as f32 - BLOSUM62_LN_K) / LN_2
}

/// Convert raw k-mer candidates directly to `AlignedEdge` when `--no-refine` is enabled.
pub fn candidates_to_kmer_edges(candidates: &[CandidatePair]) -> Vec<AlignedEdge> {
    candidates
        .iter()
        .map(|c| AlignedEdge {
            u: c.u.min(c.v),
            v: c.u.max(c.v),
            score: c.jaccard,
            aln_len: 0,
            cov_u: 1.0,
            cov_v: 1.0,
        })
        .collect()
}

fn pairs_to_csr(n: usize, pairs: &[(ProteinId, ProteinId)]) -> (Vec<usize>, Vec<u32>) {
    let mut deg = vec![0usize; n];
    for &(a, b) in pairs {
        if a != b {
            deg[a.min(b) as usize] += 1;
        }
    }
    let mut offsets = vec![0usize; n + 1];
    for i in 0..n {
        offsets[i + 1] = offsets[i] + deg[i];
    }
    let mut targets = vec![0u32; offsets[n]];
    let mut cur = offsets[..n].to_vec();
    for &(a, b) in pairs {
        if a != b {
            let (u, v) = (a.min(b), a.max(b));
            let pos = cur[u as usize];
            targets[pos] = v;
            cur[u as usize] += 1;
        }
    }
    (offsets, targets)
}

const CPU_PROGRESS_FLUSH: u64 = 16_384; // ~16M DP cells per progress update

/// Work unit proportional to Gotoh SW DP cells (1 unit = 1,024 cells, rounded up).
/// Each pair has total progress budget `2 * sw_work` (one share each for forward and reverse passes).
#[inline]
fn sw_work(len_u: u32, len_v: u32) -> u64 {
    (u64::from(len_u) * u64::from(len_v)).div_ceil(1024)
}

fn csr_sw_work(proteomes: &ProteomeSet, offsets: &[usize], targets: &[u32]) -> u64 {
    (0..proteomes.num_proteins())
        .into_par_iter()
        .map(|u| {
            let lu = proteomes.seq_len(u as u32);
            if lu == 0 {
                return 0;
            }
            targets[offsets[u]..offsets[u + 1]]
                .iter()
                .map(|&v| 2 * sw_work(lu, proteomes.seq_len(v)))
                .sum::<u64>()
        })
        .sum()
}

fn align_csr_chunks(
    proteomes: &ProteomeSet,
    offsets: &[usize],
    targets: &[u32],
    params: &AlignParams,
    forward_kernel: SwKernel,
    progress: Option<&ProgressBar>,
) -> Vec<AlignedEdge> {
    if targets.is_empty() {
        return Vec::new();
    }
    let n = proteomes.num_proteins();
    let mut work: Vec<(u32, usize, usize, u64)> = Vec::new();
    for u in 0..n {
        let s = offsets[u];
        let e = offsets[u + 1];
        if s == e {
            continue;
        }
        let lu = proteomes.seq_len(u as u32) as usize;
        let max_chunk = if lu >= 1024 {
            (32_768 / lu).max(1)
        } else {
            128
        };
        let mut cur = s;
        while cur < e {
            let nxt = (cur + max_chunk).min(e);
            let est: u64 = targets[cur..nxt]
                .iter()
                .map(|&v| sw_work(lu as u32, proteomes.seq_len(v)))
                .sum();
            work.push((u as u32, cur, nxt, est));
            cur = nxt;
        }
    }
    // Longest-processing-time-first prevents a giant query chunk from stalling at 99%.
    work.par_sort_unstable_by_key(|&(_, _, _, est)| std::cmp::Reverse(est));

    let matrix = StaticMatrix::blosum62();

    // Stream edges into one shared Vec in 4096-edge batches to avoid holding duplicate chunk copies.
    let shared_edges = Mutex::new(Vec::<AlignedEdge>::with_capacity(targets.len().min(65536)));
    let next_work = AtomicUsize::new(0);
    let n_workers = rayon::current_num_threads().max(1);

    (0..n_workers).into_par_iter().for_each(|_| {
        let mut local_out = Vec::<AlignedEdge>::with_capacity(4096);
        let mut rev_u = Vec::<u8>::new();
        let mut rev_v = Vec::<u8>::new();
        let mut pending = 0u64;
        let mut report = |delta: u64, force: bool| {
            pending += delta;
            if let Some(pb) = progress
                && (pending >= CPU_PROGRESS_FLUSH || (force && pending > 0))
            {
                pb.inc(pending);
                pending = 0;
            }
        };
        loop {
            let wi = next_work.fetch_add(1, Ordering::Relaxed);
            if wi >= work.len() {
                break;
            }
            let (u, s, e, est) = work[wi];
            let seq_u = proteomes.seq(u);
            let lu = seq_u.len();
            let Some(prof) = RawProfile::create(seq_u, matrix) else {
                report(2 * est, false);
                continue;
            };

            for &v in &targets[s..e] {
                let seq_v = proteomes.seq(v);
                let lv = seq_v.len();
                let w = sw_work(lu as u32, lv as u32);
                let Some((sw_score, end_q, end_r)) = prof.align(seq_v, params, forward_kernel)
                else {
                    report(2 * w, false);
                    continue;
                };

                if sw_score <= 0 {
                    report(2 * w, false);
                    continue;
                }
                let bitscore = sw_score_to_bitscore(sw_score);
                if !passes_pairwise_evalue(bitscore, lu, lv, params.max_pair_evalue) {
                    report(2 * w, false);
                    continue;
                }

                // Starts cannot precede zero. Apply the same coverage filter to the largest
                // possible spans before allocating or aligning the reversed prefixes.
                let metrics = |q: usize, r: usize| {
                    let len = q.max(r) as u32;
                    let cov_u = q as f32 / lu as f32;
                    let cov_v = r as f32 / lv as f32;
                    if cov_u.max(cov_v) < params.min_max_cov {
                        return None;
                    }
                    Some((len, cov_u, cov_v))
                };
                if metrics(end_q, end_r).is_none() {
                    report(2 * w, false);
                    continue;
                }
                report(w, false);

                rev_u.clear();
                rev_u.extend(seq_u[..end_q].iter().rev().copied());
                rev_v.clear();
                rev_v.extend(seq_v[..end_r].iter().rev().copied());

                // Preserve the original full-prefix fallback on a failed reverse call.
                let (_, q_span, r_span) = RawProfile::create(&rev_u, matrix)
                    .and_then(|reverse| reverse.align(&rev_v, params, SwKernel::Scan))
                    .unwrap_or((0, end_q, end_r));
                report(w, false);
                let Some((aln_len, cov_u, cov_v)) = metrics(q_span, r_span) else {
                    continue;
                };

                local_out.push(AlignedEdge {
                    u,
                    v,
                    score: bitscore,
                    aln_len,
                    cov_u,
                    cov_v,
                });
            }
            if local_out.len() >= 4096 {
                shared_edges.lock().unwrap().extend_from_slice(&local_out);
                local_out.clear();
            }
        }
        report(0, true);
        if !local_out.is_empty() {
            shared_edges.lock().unwrap().extend_from_slice(&local_out);
        }
    });

    let mut edges = shared_edges.into_inner().unwrap();
    edges.par_sort_unstable_by_key(|e| (e.u, e.v));
    edges
}

/// Reuse one forward profile per query. Reverse the two prefixes ending at the
/// optimal hit to recover the exact spans. Both passes retry saturated scores in 32 bits.
pub fn align_pairs_parasail(
    proteomes: &ProteomeSet,
    pairs: &[(ProteinId, ProteinId)],
    params: &AlignParams,
) -> Vec<AlignedEdge> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let (offsets, targets) = pairs_to_csr(proteomes.num_proteins(), pairs);
    align_csr_chunks(proteomes, &offsets, &targets, params, SwKernel::Scan, None)
}

/// Round 1 is sorted by (u, v), so only incoming edges need an extra index.
fn index_giant_incoming(
    edges: &[AlignedEdge],
    components: &[Vec<u32>],
    n: usize,
    rescue_max: usize,
) -> Vec<Vec<u32>> {
    if components.iter().all(|c| c.len() <= rescue_max) {
        return Vec::new();
    }

    let mut in_giant = vec![false; n];
    for members in components.iter().filter(|c| c.len() > rescue_max) {
        for &u in members {
            in_giant[u as usize] = true;
        }
    }
    let mut incoming = vec![Vec::new(); n];
    for (i, e) in edges.iter().enumerate() {
        if in_giant[e.v as usize] {
            incoming[e.v as usize].push(u32::try_from(i).expect("edge count exceeds u32::MAX"));
        }
    }
    incoming
}

fn top_neighbors(
    edges: &[AlignedEdge],
    incoming: &[u32],
    hub: u32,
    k: usize,
    neighbors: &mut Vec<(f32, u32)>,
) {
    // With u < v, incoming edges precede outgoing ones. Preserve this order for ties.
    neighbors.clear();
    for &i in incoming {
        let e = &edges[i as usize];
        neighbors.push((e.score, e.u));
    }
    let start = edges.partition_point(|e| e.u < hub);
    for e in edges[start..].iter().take_while(|e| e.u == hub) {
        neighbors.push((e.score, e.v));
    }
    if neighbors.len() > k {
        neighbors.select_nth_unstable_by(k, |a, b| b.0.total_cmp(&a.0));
        neighbors.truncate(k);
    }
}

pub(crate) fn refine_and_rescue_csr_with_progress(
    proteomes: &ProteomeSet,
    candidates: CandidateCsr,
    params: &AlignParams,
    ui: Option<&crate::ui::Ui>,
) -> Vec<AlignedEdge> {
    #[cfg(feature = "gpu")]
    let gpu = if params.use_gpu {
        let init_bar = ui.map(|ui| ui.progress(2, "Build graph", "initializing GPU...", None));
        let ctx = crate::graph::gpu_sw::GpuSwContext::try_new(proteomes);
        if let Some(bar) = init_bar {
            bar.finish_and_clear();
        }
        if let Some(ui) = ui {
            match ctx.as_ref() {
                Some(g) => ui.print_detail("GPU", g.adapter_name()),
                None => ui.print_warning(
                    "No compatible GPU adapter found; falling back to CPU Parasail",
                    None,
                ),
            }
        }
        ctx
    } else {
        None
    };

    let run = |label: &str, offsets: &[usize], targets: &[u32], kernel| {
        #[cfg(feature = "gpu")]
        if let Some(ctx) = gpu.as_ref() {
            let prep = ui.map(|ui| ui.progress(2, "Build graph", "preparing pairs...", None));
            let (pairs, total_work) = prepare_gpu_pairs(proteomes, offsets, targets);
            if let Some(bar) = prep {
                bar.finish_and_clear();
            }
            let display_label = format!("{label} (GPU)");
            let progress =
                ui.map(|ui| ui.progress(2, "Build graph", &display_label, Some(total_work)));
            let edges = align_csr_gpu(proteomes, &pairs, params, kernel, ctx, progress.as_ref());
            if let Some(bar) = progress {
                bar.finish_and_clear();
            }
            return edges;
        }
        let total_work = csr_sw_work(proteomes, offsets, targets);
        let progress = ui.map(|ui| ui.progress(2, "Build graph", label, Some(total_work)));
        let edges = align_csr_chunks(
            proteomes,
            offsets,
            targets,
            params,
            kernel,
            progress.as_ref(),
        );
        if let Some(bar) = progress {
            bar.finish_and_clear();
        }
        edges
    };

    let n = proteomes.num_proteins();
    let mut ids = HashMap::new();
    let mut first = Vec::with_capacity(n);
    let mut last = vec![0; n];
    for u in 0..n as u32 {
        let a = *ids.entry(proteomes.seq(u)).or_insert(u);
        first.push(a);
        last[a as usize] = u;
    }
    let dedup = n - ids.len() >= n.div_ceil(20);
    drop(ids);

    // Keep direction and distinct IDs, even for identical sequences: first(u) <= u < v <= last(v).
    let key = |(u, v): (u32, u32)| (first[u as usize], last[first[v as usize] as usize]);
    let align = |label: &str, offsets: &[usize], targets: &[u32], kernel| {
        if !dedup {
            return run(label, offsets, targets, kernel);
        }
        let pairs = || {
            offsets
                .windows(2)
                .enumerate()
                .flat_map(|(u, w)| targets[w[0]..w[1]].iter().map(move |&v| (u as u32, v)))
        };
        let mut jobs: Vec<_> = pairs().map(key).collect();
        jobs.par_sort_unstable();
        jobs.dedup();
        let (rows, cols) = pairs_to_csr(n, &jobs);
        drop(jobs);
        let hits = run(label, &rows, &cols, kernel);
        // Restore only pairs actually requested in this round, including sparse rescue requests.
        pairs()
            .filter_map(|(u, v)| {
                let i = hits
                    .binary_search_by_key(&key((u, v)), |e| (e.u, e.v))
                    .ok()?;
                Some(AlignedEdge { u, v, ..hits[i] })
            })
            .collect()
    };

    let mut edges = align(
        "SW align",
        &candidates.offsets,
        &candidates.targets,
        SwKernel::Scan,
    );
    if params.rescue_max == 0 || edges.is_empty() {
        return edges;
    }

    let rescue_prep = ui.map(|ui| ui.progress(2, "Build graph", "finding rescue pairs...", None));
    let pairs = rescue_pairs(n, &edges, &candidates, params);
    drop(candidates);
    let rescue_csr = (!pairs.is_empty()).then(|| pairs_to_csr(n, &pairs));
    drop(pairs);
    if let Some(bar) = rescue_prep {
        bar.finish_and_clear();
    }
    if let Some((offsets, targets)) = rescue_csr {
        // The rescue screen has more weak hits. Both rounds use Scan on the reverse pass.
        let rescued = align("SW rescue", &offsets, &targets, SwKernel::Striped);
        drop(offsets);
        drop(targets);
        let merge_bar = ui.map(|ui| ui.progress(2, "Build graph", "merging edges...", None));
        edges.extend(rescued);
        edges.par_sort_unstable_by_key(|e| (e.u, e.v));
        if let Some(bar) = merge_bar {
            bar.finish_and_clear();
        }
    }
    edges
}

/// Find missing pairs without retaining the component index during the second SW round.
fn rescue_pairs(
    n: usize,
    edges: &[AlignedEdge],
    candidates: &CandidateCsr,
    params: &AlignParams,
) -> Vec<(ProteinId, ProteinId)> {
    let mut uf = UnionFind::new(n);
    let mut has_edge = vec![false; n];
    for e in edges {
        uf.union(e.u as usize, e.v as usize);
        has_edge[e.u as usize] = true;
        has_edge[e.v as usize] = true;
    }

    let mut comp_map: HashMap<usize, Vec<u32>> = HashMap::new();
    for (i, &active) in has_edge.iter().enumerate() {
        if active {
            comp_map.entry(uf.find(i)).or_default().push(i as u32);
        }
    }
    drop(uf);
    drop(has_edge);

    // Members were appended in protein ID order, as required by the upper-triangle scan.
    let comps: Vec<_> = comp_map.into_values().collect();
    let incoming = index_giant_incoming(edges, &comps, n, params.rescue_max);

    let row = |u: u32| {
        let i = u as usize;
        &candidates.targets[candidates.offsets[i]..candidates.offsets[i + 1]]
    };

    comps
        .into_par_iter()
        .fold(Vec::new, |mut local, members| {
            if members.len() <= params.rescue_max {
                // Small/medium family: complete all missing intra-component pairs via per-row
                // binary search, skipping pairs already evaluated in Round 1.
                for (i, &u) in members.iter().enumerate() {
                    let evaluated = row(u);
                    for &v in &members[i + 1..] {
                        if evaluated.binary_search(&v).is_err() {
                            local.push((u, v));
                        }
                    }
                }
            } else {
                // Giant superfamily (> rescue_max): bounded 2-hop rescue through top-K strong neighbors.
                let mut giant_seen: HashSet<u64> = HashSet::new();
                let mut nbs = Vec::new();
                for &hub in &members {
                    top_neighbors(
                        edges,
                        &incoming[hub as usize],
                        hub,
                        params.two_hop_top_k,
                        &mut nbs,
                    );
                    for (i, &(_, a)) in nbs.iter().enumerate() {
                        for &(_, b) in &nbs[i + 1..] {
                            let (u, v) = if a < b { (a, b) } else { (b, a) };
                            let key = ((u as u64) << 32) | (v as u64);
                            if giant_seen.insert(key) && row(u).binary_search(&v).is_err() {
                                local.push((u, v));
                            }
                        }
                    }
                }
            }
            local
        })
        .reduce(Vec::new, |mut a, b| {
            a.extend(b);
            a
        })
}

#[cfg(feature = "gpu")]
fn prepare_gpu_pairs(
    proteomes: &ProteomeSet,
    offsets: &[usize],
    targets: &[u32],
) -> (Vec<(u32, u32)>, u64) {
    let mut pairs = Vec::with_capacity(targets.len());
    let mut total_work = 0u64;
    for u in 0..proteomes.num_proteins() {
        let lu = proteomes.seq_len(u as u32);
        if lu == 0 {
            continue;
        }
        for &v in &targets[offsets[u]..offsets[u + 1]] {
            let lv = proteomes.seq_len(v);
            if lv == 0 {
                continue;
            }
            total_work += 2 * sw_work(lu, lv);
            pairs.push((u as u32, v));
        }
    }
    // Sort ascending by (max_len, min_len): short/medium pairs on the left for GPU warp coherence,
    // long & >MAX_GPU_LEN pairs on the right for CPU Parasail SIMD workers.
    pairs.par_sort_unstable_by_key(|&(u, v)| {
        let (a, b) = (proteomes.seq_len(u), proteomes.seq_len(v));
        (a.max(b), a.min(b))
    });
    (pairs, total_work)
}

#[cfg(feature = "gpu")]
fn align_csr_gpu(
    proteomes: &ProteomeSet,
    pairs: &[(u32, u32)],
    params: &AlignParams,
    forward_kernel: SwKernel,
    gpu: &crate::graph::gpu_sw::GpuSwContext,
    progress: Option<&ProgressBar>,
) -> Vec<AlignedEdge> {
    use crate::graph::gpu_sw::{MAX_GPU_LEN, SwRequest};

    if pairs.is_empty() {
        return Vec::new();
    }
    let gpu_batch = gpu.preferred_batch_size();
    const CPU_BATCH: usize = 32;

    let gpu_limit = pairs.partition_point(|&(u, v)| {
        proteomes.seq_len(u).max(proteomes.seq_len(v)) <= MAX_GPU_LEN as u32
    });

    let metrics = |q: usize, r: usize, lu: usize, lv: usize| {
        let len = q.max(r) as u32;
        let cov_u = q as f32 / lu as f32;
        let cov_v = r as f32 / lv as f32;
        (cov_u.max(cov_v) >= params.min_max_cov).then_some((len, cov_u, cov_v))
    };

    // Two-ended dynamic work-stealing cursor: GPU claims from `head` rightward, CPU from `tail` leftward.
    let cursor = Mutex::new((0usize, pairs.len()));
    let shared_edges = Mutex::new(Vec::<AlignedEdge>::with_capacity(pairs.len().min(65536)));
    let saturated = Mutex::new(Vec::<(ProteinId, ProteinId)>::new());
    let matrix = StaticMatrix::blosum62();
    let n_cpu = rayon::current_num_threads().saturating_sub(1).max(1);

    std::thread::scope(|scope| {
        // 1 lightweight feeder thread drives GPU batches from the left (shortest pairs first).
        scope.spawn(|| {
            let mut fwd_reqs = Vec::<SwRequest>::with_capacity(gpu_batch);
            let mut rev_reqs = Vec::<SwRequest>::new();
            let mut rev_meta = Vec::<(u32, u32, f32, usize, usize)>::new();
            let mut local_edges = Vec::<AlignedEdge>::with_capacity(4096);
            let mut local_sat = Vec::<(ProteinId, ProteinId)>::new();

            loop {
                let (lo, hi) = {
                    let mut guard = cursor.lock().unwrap();
                    let avail = guard.1.min(gpu_limit).saturating_sub(guard.0);
                    if avail == 0 {
                        break;
                    }
                    let take = avail.min(gpu_batch);
                    let start = guard.0;
                    guard.0 += take;
                    (start, start + take)
                };

                fwd_reqs.clear();
                for &(u, v) in &pairs[lo..hi] {
                    let len_u = proteomes.seq_len(u);
                    let len_v = proteomes.seq_len(v);
                    fwd_reqs.push(SwRequest {
                        u,
                        v,
                        len_u,
                        len_v,
                        weight: sw_work(len_u, len_v),
                        reverse: false,
                    });
                }

                let fwd_hits =
                    gpu.score_batch(&fwd_reqs, params.gap_open, params.gap_extend, progress);
                rev_reqs.clear();
                rev_meta.clear();
                let mut skipped_rev_work = 0u64;
                let mut extra_sat_work = 0u64;
                for (req, hit) in fwd_reqs.iter().zip(&fwd_hits) {
                    if hit.score < 0 {
                        local_sat.push((req.u, req.v));
                        // Forward pass already credited `req.weight`; CPU fallback credits `2 * req.weight`.
                        extra_sat_work += req.weight;
                        continue;
                    }
                    if hit.score == 0 {
                        skipped_rev_work += req.weight;
                        continue;
                    }
                    let (lu, lv) = (req.len_u as usize, req.len_v as usize);
                    let bitscore = sw_score_to_bitscore(hit.score);
                    if !passes_pairwise_evalue(bitscore, lu, lv, params.max_pair_evalue) {
                        skipped_rev_work += req.weight;
                        continue;
                    }
                    let end_u = hit.end_u.min(lu);
                    let end_v = hit.end_v.min(lv);
                    if metrics(end_u, end_v, lu, lv).is_none() {
                        skipped_rev_work += req.weight;
                        continue;
                    }
                    rev_reqs.push(SwRequest {
                        u: req.u,
                        v: req.v,
                        len_u: end_u as u32,
                        len_v: end_v as u32,
                        weight: req.weight,
                        reverse: true,
                    });
                    rev_meta.push((req.u, req.v, bitscore, lu, lv));
                }
                if let Some(pb) = progress {
                    if extra_sat_work > 0 {
                        pb.inc_length(extra_sat_work);
                    }
                    if skipped_rev_work > 0 {
                        pb.inc(skipped_rev_work);
                    }
                }

                if !rev_reqs.is_empty() {
                    let rev_hits =
                        gpu.score_batch(&rev_reqs, params.gap_open, params.gap_extend, progress);
                    let mut rev_sat_work = 0u64;
                    for ((&(u, v, bitscore, lu, lv), req), hit) in
                        rev_meta.iter().zip(rev_reqs.iter()).zip(&rev_hits)
                    {
                        if hit.score < 0 {
                            local_sat.push((u, v));
                            // Both GPU passes were credited; CPU fallback credits `2 * req.weight`.
                            rev_sat_work += 2 * req.weight;
                            continue;
                        }
                        let q_span = if hit.end_u > 0 {
                            hit.end_u.min(req.len_u as usize)
                        } else {
                            req.len_u as usize
                        };
                        let r_span = if hit.end_v > 0 {
                            hit.end_v.min(req.len_v as usize)
                        } else {
                            req.len_v as usize
                        };
                        if let Some((aln_len, cov_u, cov_v)) = metrics(q_span, r_span, lu, lv) {
                            local_edges.push(AlignedEdge {
                                u,
                                v,
                                score: bitscore,
                                aln_len,
                                cov_u,
                                cov_v,
                            });
                        }
                    }
                    if let Some(pb) = progress
                        && rev_sat_work > 0
                    {
                        pb.inc_length(rev_sat_work);
                    }
                }
                if local_edges.len() >= 4096 {
                    shared_edges.lock().unwrap().extend_from_slice(&local_edges);
                    local_edges.clear();
                }
            }
            if !local_edges.is_empty() {
                shared_edges.lock().unwrap().extend_from_slice(&local_edges);
            }
            if !local_sat.is_empty() {
                saturated.lock().unwrap().extend_from_slice(&local_sat);
            }
        });

        // CPU Rayon workers steal from the right (longest & >MAX_GPU_LEN pairs first).
        (0..n_cpu).into_par_iter().for_each(|_| {
            let mut local_edges = Vec::<AlignedEdge>::with_capacity(1024);
            let mut chunk_pairs = Vec::<(u32, u32)>::with_capacity(CPU_BATCH);
            let mut rev_u = Vec::<u8>::new();
            let mut rev_v = Vec::<u8>::new();
            let mut pending = 0u64;
            let mut report = |delta: u64, force: bool| {
                pending += delta;
                if let Some(pb) = progress
                    && (pending >= CPU_PROGRESS_FLUSH || (force && pending > 0))
                {
                    pb.inc(pending);
                    pending = 0;
                }
            };

            loop {
                let (lo, hi) = {
                    let mut guard = cursor.lock().unwrap();
                    let avail = guard.1.saturating_sub(guard.0);
                    if avail == 0 {
                        break;
                    }
                    let (tu, tv) = pairs[guard.1 - 1];
                    let tail_max = proteomes.seq_len(tu).max(proteomes.seq_len(tv));
                    let batch = if tail_max >= 1500 { 4 } else { CPU_BATCH };
                    let take = avail.min(batch);
                    guard.1 -= take;
                    (guard.1, guard.1 + take)
                };

                chunk_pairs.clear();
                chunk_pairs.extend_from_slice(&pairs[lo..hi]);
                chunk_pairs.sort_unstable_by_key(|&(u, _)| u);

                let mut i = 0;
                while i < chunk_pairs.len() {
                    let u = chunk_pairs[i].0;
                    let mut j = i + 1;
                    while j < chunk_pairs.len() && chunk_pairs[j].0 == u {
                        j += 1;
                    }
                    let seq_u = proteomes.seq(u);
                    let lu = seq_u.len();
                    if let Some(prof) = RawProfile::create(seq_u, matrix) {
                        for &(_, v) in &chunk_pairs[i..j] {
                            let seq_v = proteomes.seq(v);
                            let lv = seq_v.len();
                            let w = sw_work(lu as u32, lv as u32);
                            let Some((sw_score, end_q, end_r)) =
                                prof.align(seq_v, params, forward_kernel)
                            else {
                                report(2 * w, false);
                                continue;
                            };
                            if sw_score <= 0 {
                                report(2 * w, false);
                                continue;
                            }
                            let bitscore = sw_score_to_bitscore(sw_score);
                            if !passes_pairwise_evalue(bitscore, lu, lv, params.max_pair_evalue) {
                                report(2 * w, false);
                                continue;
                            }
                            if metrics(end_q, end_r, lu, lv).is_none() {
                                report(2 * w, false);
                                continue;
                            }
                            report(w, false);
                            rev_u.clear();
                            rev_u.extend(seq_u[..end_q].iter().rev().copied());
                            rev_v.clear();
                            rev_v.extend(seq_v[..end_r].iter().rev().copied());
                            let (_, q_span, r_span) = RawProfile::create(&rev_u, matrix)
                                .and_then(|rev| rev.align(&rev_v, params, SwKernel::Scan))
                                .unwrap_or((0, end_q, end_r));
                            report(w, false);
                            if let Some((aln_len, cov_u, cov_v)) = metrics(q_span, r_span, lu, lv) {
                                local_edges.push(AlignedEdge {
                                    u,
                                    v,
                                    score: bitscore,
                                    aln_len,
                                    cov_u,
                                    cov_v,
                                });
                            }
                        }
                    } else {
                        let missed: u64 = chunk_pairs[i..j]
                            .iter()
                            .map(|&(_, v)| 2 * sw_work(lu as u32, proteomes.seq_len(v)))
                            .sum();
                        report(missed, false);
                    }
                    i = j;
                }
                if local_edges.len() >= 4096 {
                    shared_edges.lock().unwrap().extend_from_slice(&local_edges);
                    local_edges.clear();
                }
            }
            report(0, true);
            if !local_edges.is_empty() {
                shared_edges.lock().unwrap().extend_from_slice(&local_edges);
            }
        });
    });

    let mut edges = shared_edges.into_inner().unwrap();
    let sat = saturated.into_inner().unwrap();
    if !sat.is_empty() {
        let (fb_off, fb_tgt) = pairs_to_csr(proteomes.num_proteins(), &sat);
        edges.extend(align_csr_chunks(
            proteomes,
            &fb_off,
            &fb_tgt,
            params,
            SwKernel::Scan,
            progress,
        ));
    }
    edges.par_sort_unstable_by_key(|e| (e.u, e.v));
    edges
}

#[cfg(test)]
mod tests {
    use super::*;
    use compact_str::CompactString;

    #[test]
    fn reverse_pass_keeps_short_local_hit_below_coverage_threshold() {
        let shared = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKL";
        let q = format!("{}{shared}", "M".repeat(90));
        let r = format!("{}{shared}", "Q".repeat(90));
        let proteomes = ProteomeSet {
            species_names: vec!["A".into(), "B".into()],
            protein_names: vec![CompactString::new("a"), CompactString::new("b")],
            protein_species: vec![0, 1],
            seq_buf: [q.as_bytes(), r.as_bytes()].concat(),
            seq_offsets: vec![0, q.len(), q.len() + r.len()],
        };

        let edges = align_pairs_parasail(&proteomes, &[(0, 1)], &AlignParams::default());
        assert!(edges.is_empty(), "short C-terminal hit must fail coverage");
    }

    #[test]
    fn align_recovers_exact_span_for_shifted_domain() {
        let shared = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKL";
        let q = format!("{}{shared}{}", "G".repeat(20), "P".repeat(30));
        let r = format!("{}{shared}{}", "S".repeat(30), "T".repeat(20));
        let proteomes = ProteomeSet {
            species_names: vec!["A".into(), "B".into()],
            protein_names: vec![CompactString::new("a"), CompactString::new("b")],
            protein_species: vec![0, 1],
            seq_buf: [q.as_bytes(), r.as_bytes()].concat(),
            seq_offsets: vec![0, q.len(), q.len() + r.len()],
        };

        let edges = align_pairs_parasail(&proteomes, &[(0, 1)], &AlignParams::default());
        assert_eq!(edges.len(), 1);
        assert_eq!(edges[0].aln_len, shared.len() as u32);
        assert!((edges[0].cov_u - 0.5).abs() < 1e-3);
        assert!((edges[0].cov_v - 0.5).abs() < 1e-3);
    }

    #[test]
    fn giant_neighbors_keep_edge_order_and_ties() {
        let edge = |u, v, score| AlignedEdge {
            u,
            v,
            score,
            aln_len: 50,
            cov_u: 1.0,
            cov_v: 1.0,
        };
        let edges = [
            edge(0, 2, 60.0),
            edge(1, 2, 70.0),
            edge(2, 3, 60.0),
            edge(2, 4, 60.0),
            edge(5, 6, 90.0),
        ];
        let components = [vec![0, 1, 2, 3, 4], vec![5, 6]];
        assert!(index_giant_incoming(&edges, &components, 7, 5).is_empty());
        let incoming = index_giant_incoming(&edges, &components, 7, 2);
        assert!(incoming[6].is_empty());

        let mut neighbors = Vec::new();
        let mut expected = [(60.0_f32, 0), (70.0, 1), (60.0, 3), (60.0, 4)];
        top_neighbors(&edges, &incoming[2], 2, 4, &mut neighbors);
        assert_eq!(neighbors, expected);

        // The cutoff splits a tie. Match the original two-sided neighbor list exactly.
        expected.select_nth_unstable_by(2, |a, b| b.0.total_cmp(&a.0));
        top_neighbors(&edges, &incoming[2], 2, 2, &mut neighbors);
        assert_eq!(neighbors, expected[..2]);
        top_neighbors(&edges, &incoming[4], 4, 2, &mut neighbors);
        assert_eq!(neighbors, [(60.0, 2)]);
    }

    #[test]
    fn pairwise_karlin_altschul_scales_with_protein_lengths() {
        // Short 60aa pair needs log2(3600 / 1e-8) ~= 38.4 bits; giant 3000aa pair needs ~49.7 bits.
        assert!(passes_pairwise_evalue(39.0, 60, 60, 1e-8));
        assert!(!passes_pairwise_evalue(38.0, 60, 60, 1e-8));
        assert!(!passes_pairwise_evalue(45.0, 3000, 3000, 1e-8));
        assert!(passes_pairwise_evalue(50.0, 3000, 3000, 1e-8));
    }

    #[test]
    fn parasail_gap_convention_matches_blast_11_1_and_ka_constants() {
        // Two identical 20-residue tryptophan runs except a single internal deletion of 1 residue.
        // BLOSUM62(W, W) = 11: 20 matches = 220; with a single gap of length 1, Parasail
        // charges `gap_open` (12), giving 20 * 11 - 12 = 208 (matching NCBI BLAST 11/1: 11 + 1*1).
        let q = b"WWWWWWWWWWWWWWWWWWWW";
        let r = b"WWWWWWWWWWAWWWWWWWWWW";
        let matrix = StaticMatrix::blosum62();
        let prof = RawProfile::create(q, matrix).expect("profile");
        let (score, _, _) = prof
            .align(r, &AlignParams::default(), SwKernel::Scan)
            .expect("alignment");
        assert_eq!(score, 20 * 11 - 12);

        let expected_bits = (0.267_f64 * 208.0 - 0.041_f64.ln()) / std::f64::consts::LN_2;
        assert!((sw_score_to_bitscore(208) as f64 - expected_bits).abs() < 1e-4);
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn gpu_sw_matches_parasail_exactly() {
        use crate::types::SpeciesId;
        let aa = b"ARNDCQEGHILKMFPSTWYVBZX";
        let mut seqs = Vec::new();
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_u64 = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        // Mix of homologous mutated pairs, unrelated pairs, short/medium sequences, and ambiguous letters.
        for i in 0..80 {
            let len = 50 + (next_u64() as usize % 350);
            let mut s = Vec::with_capacity(len);
            if i % 2 == 1 {
                let parent: &Vec<u8> = &seqs[i - 1];
                for &b in parent {
                    let r = next_u64() % 100;
                    if r < 72 {
                        s.push(b);
                    } else if r < 92 {
                        s.push(aa[next_u64() as usize % aa.len()]);
                    } else if r < 96 {
                        s.push(b);
                        s.push(aa[next_u64() as usize % 20]);
                    }
                }
                if s.is_empty() {
                    s.push(b'A');
                }
            } else {
                for _ in 0..len {
                    s.push(aa[next_u64() as usize % aa.len()]);
                }
            }
            seqs.push(s);
        }
        let mut seq_buf = Vec::new();
        let mut seq_offsets = vec![0usize];
        let mut protein_names = Vec::new();
        let mut protein_species = Vec::new();
        for (i, s) in seqs.into_iter().enumerate() {
            protein_names.push(format!("p{i}").into());
            protein_species.push((i % 2) as SpeciesId);
            seq_buf.extend_from_slice(&s);
            seq_offsets.push(seq_buf.len());
        }
        let proteomes = ProteomeSet {
            species_names: vec!["spA".into(), "spB".into()],
            protein_names,
            protein_species,
            seq_buf,
            seq_offsets,
        };
        let mut pairs = Vec::new();
        for u in 0..80u32 {
            for v in (u + 1)..80u32 {
                if u % 2 != v % 2 {
                    pairs.push((u, v));
                }
            }
        }
        let Some(gpu) = crate::graph::gpu_sw::GpuSwContext::try_new(&proteomes) else {
            eprintln!("skipping gpu_sw_matches_parasail_exactly: no GPU adapter");
            return;
        };
        let params = AlignParams::default();
        let (offsets, targets) = pairs_to_csr(proteomes.num_proteins(), &pairs);
        let cpu_total = csr_sw_work(&proteomes, &offsets, &targets);
        let cpu_pb = ProgressBar::hidden();
        cpu_pb.set_length(cpu_total);
        let cpu_edges = align_csr_chunks(
            &proteomes,
            &offsets,
            &targets,
            &params,
            SwKernel::Scan,
            Some(&cpu_pb),
        );
        assert_eq!(cpu_pb.position(), cpu_total);

        let (sorted_pairs, gpu_total) = prepare_gpu_pairs(&proteomes, &offsets, &targets);
        let gpu_pb = ProgressBar::hidden();
        gpu_pb.set_length(gpu_total);
        let gpu_edges = align_csr_gpu(
            &proteomes,
            &sorted_pairs,
            &params,
            SwKernel::Scan,
            &gpu,
            Some(&gpu_pb),
        );
        assert_eq!(gpu_pb.position(), gpu_pb.length().unwrap());
        assert_eq!(cpu_edges.len(), gpu_edges.len());
        for (c, g) in cpu_edges.iter().zip(&gpu_edges) {
            assert_eq!((c.u, c.v), (g.u, g.v));
            assert!(
                (c.score - g.score).abs() < 1e-5,
                "score mismatch on ({}, {})",
                c.u,
                c.v
            );
            assert_eq!(
                c.aln_len, g.aln_len,
                "aln_len mismatch on ({}, {})",
                c.u, c.v
            );
        }
    }
}
