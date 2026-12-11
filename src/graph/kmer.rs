use std::sync::Mutex;
use std::sync::atomic::{AtomicU32, AtomicU64, AtomicUsize, Ordering};

use rayon::prelude::*;

use crate::types::{CandidatePair, ProteinId, ProteomeSet};

/// Cap per-block postings at ~25M entries (~100 MiB) so peak memory stays bounded even on
/// 250k–1M+ protein datasets while small/medium datasets stay single-block with zero overhead.
const MAX_BLOCK_POSTINGS: usize = 25_000_000;

/// Seed extraction strategy for inverted-index Jaccard candidate screening.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedMode {
    /// Murphy-12 reduced alphabet with spaced seed `1110111` (weight 6, span 7; default).
    SpacedMurphy12,
    /// Murphy-12 reduced alphabet with longer spaced seed `111010111` (weight 7, span 9; `--fast`).
    SpacedMurphy12Fast,
    /// Exact 20-letter contiguous k-mer (`k` in 5..=6, when `-k` is explicitly passed).
    Exact { k: u8 },
}

impl SeedMode {
    pub fn label(self) -> String {
        match self {
            Self::SpacedMurphy12 => "m12(1110111)".to_string(),
            Self::SpacedMurphy12Fast => "m12(111010111)".to_string(),
            Self::Exact { k } => format!("k={k}"),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct KmerParams {
    pub mode: SeedMode,
    pub min_jaccard: f32,
    pub max_postings: usize,
}

impl Default for KmerParams {
    fn default() -> Self {
        Self {
            mode: SeedMode::SpacedMurphy12,
            min_jaccard: 0.012,
            max_postings: 2000,
        }
    }
}

/// Compact CSR representation of upper-triangle (`u < v`) candidate pairs.
/// Rows are sorted ascending and deduplicated (4 bytes per pair).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CandidateCsr {
    pub offsets: Vec<usize>,
    pub targets: Vec<u32>,
}

impl CandidateCsr {
    pub fn empty(n: usize) -> Self {
        Self {
            offsets: vec![0; n + 1],
            targets: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.targets.len()
    }

    pub fn is_empty(&self) -> bool {
        self.targets.is_empty()
    }
}

/// Each group shares one code. Unrecognized residues keep the high bit set.
const fn alphabet(groups: &[&[u8]]) -> [u8; 256] {
    let mut lookup = [u8::MAX; 256];
    let mut code = 0;
    while code < groups.len() {
        let mut i = 0;
        while i < groups[code].len() {
            lookup[groups[code][i] as usize] = code as u8;
            i += 1;
        }
        code += 1;
    }
    lookup
}

const AA20_LUT: [u8; 256] = alphabet(&[
    b"A", b"R", b"N", b"D", b"C", b"Q", b"E", b"G", b"H", b"I", b"L", b"K", b"M", b"F", b"P", b"S",
    b"T", b"W", b"Y", b"V",
]);

const M12_LUT: [u8; 256] = alphabet(&[
    b"A", b"C", b"DE", b"FYW", b"G", b"H", b"ILVM", b"KR", b"N", b"P", b"Q", b"ST",
]);

/// Append contiguous base-20 codes. An ambiguous residue breaks the rolling window.
fn contiguous_seeds(seq: &[u8], k: usize, buf: &mut Vec<u32>) {
    if seq.len() < k {
        return;
    }
    let mod_pow: u32 = 20u32.pow((k - 1) as u32);
    let mut code: u32 = 0;
    let mut run: usize = 0;
    for &b in seq {
        let a = AA20_LUT[b as usize];
        if a < 20 {
            if run >= k {
                code = (code % mod_pow) * 20 + a as u32;
            } else {
                code = code * 20 + a as u32;
                run += 1;
            }
            if run == k {
                buf.push(code);
            }
        } else {
            code = 0;
            run = 0;
        }
    }
}

#[inline]
fn triplet(a: u8, b: u8, c: u8) -> u32 {
    (a as u32 * 12 + b as u32) * 12 + c as u32
}

/// Pack the selected Murphy-12 residues. Ambiguous residues at skipped positions are allowed.
fn spaced_seeds(seq: &[u8], mapped: &mut Vec<u8>, buf: &mut Vec<u32>, fast: bool) {
    mapped.clear();
    mapped.extend(seq.iter().map(|&b| M12_LUT[b as usize]));
    const BASE: u32 = 12 * 12 * 12;
    if fast {
        // 111010111
        for w in mapped.windows(9) {
            if (w[0] | w[1] | w[2] | w[4] | w[6] | w[7] | w[8]) & 0x80 == 0 {
                let prefix = triplet(w[0], w[1], w[2]) * 12 + w[4] as u32;
                buf.push(prefix * BASE + triplet(w[6], w[7], w[8]));
            }
        }
    } else {
        // 1110111
        for w in mapped.windows(7) {
            if (w[0] | w[1] | w[2] | w[4] | w[5] | w[6]) & 0x80 == 0 {
                buf.push(triplet(w[0], w[1], w[2]) * BASE + triplet(w[4], w[5], w[6]));
            }
        }
    }
}

#[inline]
fn extract_seeds(mode: SeedMode, seq: &[u8], mapped: &mut Vec<u8>, buf: &mut Vec<u32>) {
    buf.clear();
    match mode {
        SeedMode::SpacedMurphy12 => spaced_seeds(seq, mapped, buf, false),
        SeedMode::SpacedMurphy12Fast => spaced_seeds(seq, mapped, buf, true),
        SeedMode::Exact { k } => contiguous_seeds(seq, usize::from(k), buf),
    }
    buf.sort_unstable();
    buf.dedup();
}

fn key_space_of(mode: SeedMode) -> usize {
    match mode {
        SeedMode::SpacedMurphy12 => 12usize.pow(6),
        SeedMode::SpacedMurphy12Fast => 12usize.pow(7),
        SeedMode::Exact { k } => 20usize.pow(u32::from(k)),
    }
}

#[inline]
fn rank_in_bitmap(repeated: &[u64], bases: &[u32], code: u32) -> Option<usize> {
    let word = (code >> 6) as usize;
    let bit = 1u64 << (code & 63);
    let mask = repeated[word];
    if mask & bit == 0 {
        return None;
    }
    Some((bases[word] + (mask & (bit - 1)).count_ones()) as usize)
}

/// Run `on_seed(pid, code)` in parallel for every extracted seed of every non-empty protein in `range`.
fn for_each_protein_seed(
    proteomes: &ProteomeSet,
    kcounts: &[u32],
    mode: SeedMode,
    range: std::ops::Range<usize>,
    on_seed: impl Fn(usize, u32) + Sync,
) {
    range.into_par_iter().for_each_init(
        || (Vec::<u8>::new(), Vec::<u32>::new()),
        |(mapped, buf), pid| {
            if kcounts[pid] == 0 {
                return;
            }
            extract_seeds(mode, proteomes.seq(pid as ProteinId), mapped, buf);
            for &code in buf.iter() {
                on_seed(pid, code);
            }
        },
    );
}

/// Global seed metadata shared across all target blocks:
/// `global_counts` preserves the exact global `<= max_postings` filter even when `postings` is blocked.
struct SeedMeta {
    kcounts: Vec<u32>,
    repeated: Vec<u64>,
    bases: Vec<u32>,
    keys: usize,
    total_postings: usize,
    /// Global counts for `n_blocks == 1` reuse, or `0` for keys exceeding `max_postings`.
    global_counts: Vec<u32>,
}

impl SeedMeta {
    #[inline]
    fn dense_id(&self, code: u32) -> Option<usize> {
        rank_in_bitmap(&self.repeated, &self.bases, code)
    }

    fn build(proteomes: &ProteomeSet, params: &KmerParams) -> Option<Self> {
        let n = proteomes.num_proteins();
        let key_space = key_space_of(params.mode);
        let words = key_space.div_ceil(64);

        // Pass 1 (parallel): record per-protein seed counts and lock-free seen/repeated bitmaps.
        let seen: Vec<AtomicU64> = (0..words).map(|_| AtomicU64::new(0)).collect();
        let repeated_a: Vec<AtomicU64> = (0..words).map(|_| AtomicU64::new(0)).collect();
        let kcounts: Vec<u32> = (0..n)
            .into_par_iter()
            .map_init(
                || (Vec::<u8>::new(), Vec::<u32>::new()),
                |(mapped, buf), pid| {
                    extract_seeds(params.mode, proteomes.seq(pid as ProteinId), mapped, buf);
                    for &code in buf.iter() {
                        let w = (code >> 6) as usize;
                        let bit = 1u64 << (code & 63);
                        if (repeated_a[w].load(Ordering::Relaxed) & bit) != 0 {
                            continue;
                        }
                        let prev = seen[w].fetch_or(bit, Ordering::Relaxed);
                        if (prev & bit) != 0 {
                            repeated_a[w].fetch_or(bit, Ordering::Relaxed);
                        }
                    }
                    buf.len() as u32
                },
            )
            .collect();
        drop(seen);

        let repeated: Vec<u64> = repeated_a.into_iter().map(AtomicU64::into_inner).collect();
        let mut bases = Vec::with_capacity(words);
        let mut keys = 0u32;
        for &mask in &repeated {
            bases.push(keys);
            keys += mask.count_ones();
        }
        let keys = keys as usize;
        if keys == 0 {
            return None;
        }

        // Pass 2 (parallel): count global frequencies per repeated key (capped at max_postings + 1).
        let cap = (params.max_postings as u32).saturating_add(1);
        let counts_a: Vec<AtomicU32> = (0..keys).map(|_| AtomicU32::new(0)).collect();
        for_each_protein_seed(proteomes, &kcounts, params.mode, 0..n, |_, code| {
            if let Some(id) = rank_in_bitmap(&repeated, &bases, code)
                && counts_a[id].load(Ordering::Relaxed) < cap
            {
                counts_a[id].fetch_add(1, Ordering::Relaxed);
            }
        });

        let mut total_postings = 0usize;
        let mut global_counts = Vec::with_capacity(keys);
        for c in counts_a {
            let v = c.into_inner();
            if v as usize <= params.max_postings {
                total_postings += v as usize;
                global_counts.push(v);
            } else {
                global_counts.push(0);
            }
        }
        if total_postings == 0 {
            return None;
        }

        Some(Self {
            kcounts,
            repeated,
            bases,
            keys,
            total_postings,
            global_counts,
        })
    }

    /// Build sorted postings covering target proteins `v in v_lo..v_hi` (preserving global `max_postings`).
    fn build_block<'a>(
        &'a self,
        proteomes: &'a ProteomeSet,
        params: &'a KmerParams,
        v_lo: usize,
        v_hi: usize,
    ) -> Option<SeedBlock<'a>> {
        let mut offsets = Vec::with_capacity(self.keys + 1);
        let mut total = 0usize;
        offsets.push(0u32);

        if v_lo == 0 && v_hi == proteomes.num_proteins() {
            for &v in &self.global_counts {
                total += v as usize;
                offsets
                    .push(u32::try_from(total).expect("inverted-index postings exceed u32::MAX"));
            }
        } else {
            let block_cnt: Vec<AtomicU32> = (0..self.keys).map(|_| AtomicU32::new(0)).collect();
            for_each_protein_seed(
                proteomes,
                &self.kcounts,
                params.mode,
                v_lo..v_hi,
                |_, code| {
                    if let Some(id) = self.dense_id(code)
                        && self.global_counts[id] != 0
                    {
                        block_cnt[id].fetch_add(1, Ordering::Relaxed);
                    }
                },
            );
            for c in block_cnt {
                total += c.into_inner() as usize;
                offsets.push(u32::try_from(total).expect("block postings exceed u32::MAX"));
            }
        }
        if total == 0 {
            return None;
        }

        let cursors: Vec<AtomicU32> = offsets[..self.keys]
            .iter()
            .map(|&o| AtomicU32::new(o))
            .collect();
        let postings_a: Vec<AtomicU32> = (0..total).map(|_| AtomicU32::new(0)).collect();
        for_each_protein_seed(
            proteomes,
            &self.kcounts,
            params.mode,
            v_lo..v_hi,
            |pid, code| {
                if let Some(id) = self.dense_id(code)
                    && offsets[id] != offsets[id + 1]
                {
                    let pos = cursors[id].fetch_add(1, Ordering::Relaxed) as usize;
                    postings_a[pos].store(pid as u32, Ordering::Relaxed);
                }
            },
        );
        drop(cursors);

        // The scatter is complete. Consuming the atomics lets Rust reuse their allocation.
        let mut postings: Vec<u32> = postings_a.into_iter().map(AtomicU32::into_inner).collect();

        let n_chunks = 64usize.min(self.keys).max(1);
        let keys_per_chunk = self.keys.div_ceil(n_chunks);
        let mut slices: Vec<(usize, usize, &mut [u32])> = Vec::with_capacity(n_chunks);
        let mut rest: &mut [u32] = postings.as_mut_slice();
        let mut base_off = 0usize;
        for c in 0..n_chunks {
            let ks = c * keys_per_chunk;
            if ks >= self.keys {
                break;
            }
            let ke = ((c + 1) * keys_per_chunk).min(self.keys);
            let end_off = offsets[ke] as usize;
            let (head, tail) = rest.split_at_mut(end_off - base_off);
            slices.push((ks, ke, head));
            rest = tail;
            base_off = end_off;
        }
        slices.into_par_iter().for_each(|(ks, ke, chunk)| {
            let base = offsets[ks] as usize;
            for id in ks..ke {
                let s = offsets[id] as usize - base;
                let e = offsets[id + 1] as usize - base;
                if e - s > 1 {
                    chunk[s..e].sort_unstable();
                }
            }
        });

        Some(SeedBlock {
            meta: self,
            proteomes,
            params,
            v_lo,
            offsets,
            postings,
        })
    }
}

const SCAN_BATCH: usize = 64;

/// Reusable per-worker scratch buffers for inverted-index Jaccard scanning.
struct ScanScratch {
    counts: Vec<u16>,
    touched: Vec<u32>,
    mapped: Vec<u8>,
    buf: Vec<u32>,
}

impl ScanScratch {
    fn new(block_len: usize) -> Self {
        Self {
            counts: vec![0u16; block_len],
            touched: Vec::with_capacity(256),
            mapped: Vec::new(),
            buf: Vec::new(),
        }
    }
}

/// Distribute `0..v_hi` in fixed `SCAN_BATCH` slices across `n_workers` threads so each thread
/// allocates `counts` exactly once per target block.
fn run_block_workers<F>(v_hi: usize, block_len: usize, on_batch: F)
where
    F: Fn(usize, usize, usize, &mut ScanScratch) + Sync,
{
    let active_batches = v_hi.div_ceil(SCAN_BATCH);
    let next_batch = AtomicUsize::new(0);
    let n_workers = rayon::current_num_threads().max(1);
    (0..n_workers).into_par_iter().for_each(|_| {
        let mut scratch = ScanScratch::new(block_len);
        loop {
            let bi = next_batch.fetch_add(1, Ordering::Relaxed);
            if bi >= active_batches {
                break;
            }
            let u_start = bi * SCAN_BATCH;
            let u_end = (u_start + SCAN_BATCH).min(v_hi);
            on_batch(bi, u_start, u_end, &mut scratch);
        }
    });
}

/// Sorted target postings and the global counts used to score them.
struct SeedBlock<'a> {
    meta: &'a SeedMeta,
    proteomes: &'a ProteomeSet,
    params: &'a KmerParams,
    v_lo: usize,
    offsets: Vec<u32>,
    postings: Vec<u32>,
}

impl SeedBlock<'_> {
    /// Visit each hit once, only in the upper triangle (u < v).
    #[inline]
    fn scan(&self, u: usize, scratch: &mut ScanScratch, mut on_hit: impl FnMut(u32, f32)) {
        let ku = self.meta.kcounts[u];
        if ku == 0 {
            return;
        }
        let u_u32 = u as u32;
        extract_seeds(
            self.params.mode,
            self.proteomes.seq(u_u32),
            &mut scratch.mapped,
            &mut scratch.buf,
        );
        for &code in &scratch.buf {
            let Some(id) = self.meta.dense_id(code) else {
                continue;
            };
            let s = self.offsets[id] as usize;
            let e = self.offsets[id + 1] as usize;
            if s == e {
                continue;
            }
            let slice = &self.postings[s..e];
            let sub = if u < self.v_lo {
                slice
            } else {
                if *slice.last().unwrap() <= u_u32 {
                    continue;
                }
                let pos = slice.partition_point(|&v| v <= u_u32);
                &slice[pos..]
            };
            for &v in sub {
                let idx = v as usize - self.v_lo;
                let c = &mut scratch.counts[idx];
                if *c == 0 {
                    scratch.touched.push(v);
                }
                *c = c.saturating_add(1);
            }
        }
        for &v in &scratch.touched {
            let idx = v as usize - self.v_lo;
            let inter = scratch.counts[idx] as u32;
            scratch.counts[idx] = 0;
            let uni = ku + self.meta.kcounts[v as usize] - inter;
            if uni > 0 {
                let jac = inter as f32 / uni as f32;
                if jac >= self.params.min_jaccard {
                    on_hit(v, jac);
                }
            }
        }
        scratch.touched.clear();
    }
}

/// Scan all target blocks in parallel, collecting sorted per-row hits into one batch bucket per `SCAN_BATCH`.
fn scan_blocks_batched<T: Copy + Send>(
    proteomes: &ProteomeSet,
    meta: &SeedMeta,
    params: &KmerParams,
    block_span: usize,
    make_item: impl Fn(u32, u32, f32) -> T + Sync,
    target_of: impl Fn(&T) -> u32 + Sync,
) -> Vec<Vec<T>> {
    let n = proteomes.num_proteins();
    let n_batches = n.div_ceil(SCAN_BATCH);
    let batch_out: Vec<Mutex<Vec<T>>> = (0..n_batches).map(|_| Mutex::new(Vec::new())).collect();

    for v_lo in (0..n).step_by(block_span) {
        let v_hi = (v_lo + block_span).min(n);
        let Some(block) = meta.build_block(proteomes, params, v_lo, v_hi) else {
            continue;
        };
        run_block_workers(v_hi, v_hi - v_lo, |bi, u_start, u_end, scratch| {
            let mut local = Vec::new();
            for u in u_start..u_end {
                let u_u32 = u as u32;
                let start = local.len();
                block.scan(u, scratch, |v, jac| local.push(make_item(u_u32, v, jac)));
                local[start..].sort_unstable_by_key(&target_of);
            }
            if !local.is_empty() {
                batch_out[bi].lock().unwrap().extend_from_slice(&local);
            }
        });
    }
    batch_out
        .into_iter()
        .map(|m| m.into_inner().unwrap())
        .collect()
}

/// Core target-blocked CSR candidate finder (`max_block_postings` exposed for tests).
fn find_candidates_csr_blocked(
    proteomes: &ProteomeSet,
    params: &KmerParams,
    max_block_postings: usize,
) -> CandidateCsr {
    let n = proteomes.num_proteins();
    if n < 2 || params.max_postings < 2 {
        return CandidateCsr::empty(n);
    }
    let Some(meta) = SeedMeta::build(proteomes, params) else {
        return CandidateCsr::empty(n);
    };

    let n_blocks = meta
        .total_postings
        .div_ceil(max_block_postings.max(1))
        .clamp(1, n);
    let block_span = n.div_ceil(n_blocks);

    // Single-block fast path writes sorted per-row targets directly without `(u, v)` pair buffers.
    if n_blocks == 1 {
        let Some(block) = meta.build_block(proteomes, params, 0, n) else {
            return CandidateCsr::empty(n);
        };
        let row_lens: Vec<AtomicU32> = (0..n).map(|_| AtomicU32::new(0)).collect();
        let batch_targets: Vec<Mutex<Vec<u32>>> = (0..n.div_ceil(SCAN_BATCH))
            .map(|_| Mutex::new(Vec::new()))
            .collect();

        run_block_workers(n, n, |bi, u_start, u_end, scratch| {
            let mut flat_v = Vec::new();
            for (off, row_len) in row_lens[u_start..u_end].iter().enumerate() {
                let start_len = flat_v.len();
                block.scan(u_start + off, scratch, |v, _| flat_v.push(v));
                flat_v[start_len..].sort_unstable();
                row_len.store((flat_v.len() - start_len) as u32, Ordering::Relaxed);
            }
            if !flat_v.is_empty() {
                flat_v.shrink_to_fit();
                *batch_targets[bi].lock().unwrap() = flat_v;
            }
        });
        drop(block);
        drop(meta);

        let mut csr_offsets = Vec::with_capacity(n + 1);
        let mut total = 0usize;
        csr_offsets.push(0);
        for l in row_lens {
            total += l.into_inner() as usize;
            csr_offsets.push(total);
        }
        let mut targets = Vec::with_capacity(total);
        for m in batch_targets {
            targets.extend_from_slice(&m.into_inner().unwrap());
        }
        return CandidateCsr {
            offsets: csr_offsets,
            targets,
        };
    }

    // Multi-block path (large proteomes): cap postings memory at ~MAX_BLOCK_POSTINGS.
    let mut batches = scan_blocks_batched(
        proteomes,
        &meta,
        params,
        block_span,
        |u, v, _| (u, v),
        |p| p.1,
    );
    drop(meta);

    let mut csr_offsets = vec![0usize; n + 1];
    for pairs in &mut batches {
        pairs.sort_unstable();
        for &(u, _) in pairs.iter() {
            csr_offsets[u as usize + 1] += 1;
        }
    }
    for i in 0..n {
        csr_offsets[i + 1] += csr_offsets[i];
    }
    let mut targets = Vec::with_capacity(csr_offsets[n]);
    for pairs in batches {
        targets.extend(pairs.into_iter().map(|(_, v)| v));
    }
    CandidateCsr {
        offsets: csr_offsets,
        targets,
    }
}

/// Build an exact streaming CSR seed index and return all upper-triangle (`u < v`) candidate pairs
/// meeting `min_jaccard` directly as a sorted, deduplicated `CandidateCsr`.
pub fn find_candidates_csr(proteomes: &ProteomeSet, params: &KmerParams) -> CandidateCsr {
    find_candidates_csr_blocked(proteomes, params, MAX_BLOCK_POSTINGS)
}

/// Build an exact streaming seed index and return all candidate pairs with Jaccard scores.
pub fn find_candidates(proteomes: &ProteomeSet, params: &KmerParams) -> Vec<CandidatePair> {
    let n = proteomes.num_proteins();
    if n < 2 || params.max_postings < 2 {
        return Vec::new();
    }
    let Some(meta) = SeedMeta::build(proteomes, params) else {
        return Vec::new();
    };

    let n_blocks = meta.total_postings.div_ceil(MAX_BLOCK_POSTINGS).clamp(1, n);
    let block_span = n.div_ceil(n_blocks);
    let batches = scan_blocks_batched(
        proteomes,
        &meta,
        params,
        block_span,
        |u, v, jaccard| CandidatePair { u, v, jaccard },
        |c| c.v,
    );
    drop(meta);

    let mut out = Vec::new();
    for mut batch in batches {
        if n_blocks > 1 {
            batch.sort_unstable_by_key(|c| (c.u, c.v));
        }
        out.extend(batch);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use compact_str::CompactString;

    #[test]
    fn spaced_seeds_ignore_only_masked_positions() {
        let mut mapped = Vec::new();
        let mut codes = Vec::new();
        for (mode, sequence, expected) in [
            (SeedMode::SpacedMurphy12, &b"ACEXWGH"[..], "012345"),
            (SeedMode::SpacedMurphy12Fast, &b"ACEXWXGHV"[..], "0123456"),
        ] {
            extract_seeds(mode, sequence, &mut mapped, &mut codes);
            assert_eq!(codes, [u32::from_str_radix(expected, 12).unwrap()]);
            extract_seeds(mode, &sequence[1..], &mut mapped, &mut codes);
            assert!(codes.is_empty());
            let mut invalid = sequence.to_vec();
            invalid[4] = b'X';
            extract_seeds(mode, &invalid, &mut mapped, &mut codes);
            assert!(codes.is_empty());
        }
    }

    #[test]
    fn target_blocked_csr_matches_single_block_exactly() {
        let base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWE";
        let mut seq_buf = Vec::new();
        let mut seq_offsets = vec![0usize];
        let mut protein_names = Vec::new();
        let mut protein_species = Vec::new();
        for i in 0..20 {
            let mut s = base.as_bytes().to_vec();
            for j in (i..s.len()).step_by(17) {
                s[j] = if s[j] == b'A' { b'V' } else { b'A' };
            }
            seq_buf.extend_from_slice(&s);
            seq_offsets.push(seq_buf.len());
            protein_names.push(CompactString::new(format!("p{i}")));
            protein_species.push((i % 4) as u16);
        }
        let proteomes = ProteomeSet {
            species_names: vec!["S0".into(), "S1".into(), "S2".into(), "S3".into()],
            protein_names,
            protein_species,
            seq_buf,
            seq_offsets,
        };
        let params = KmerParams {
            max_postings: 12,
            ..KmerParams::default()
        };
        let single = find_candidates_csr_blocked(&proteomes, &params, usize::MAX);
        let blocked = find_candidates_csr_blocked(&proteomes, &params, 400);
        assert!(!single.is_empty());
        assert_eq!(single, blocked);
    }
}
