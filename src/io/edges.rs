use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result, bail};
use bytemuck::{cast_slice, try_cast_slice};
use compact_str::{CompactString, format_compact};
use foldhash::{HashMap, HashMapExt};
use memchr::{memchr, memchr_iter};
use memmap2::Mmap;

use crate::types::{AlignedEdge, ProteinId, ProteomeSet};

const MAGIC: &[u8; 8] = b"OP01EDGE";

/// Save aligned edges as a compact zero-copy binary file (`edges.bin`).
pub fn write_binary_edges(path: &Path, edges: &[AlignedEdge]) -> Result<()> {
    let f = File::create(path)
        .with_context(|| format!("Failed to create binary edge cache: {}", path.display()))?;
    let mut w = BufWriter::new(f);
    w.write_all(MAGIC)?;
    let count = edges.len() as u64;
    w.write_all(&count.to_le_bytes())?;
    w.write_all(cast_slice(edges))?;
    w.flush()?;
    Ok(())
}

pub(crate) enum EdgeStorage {
    Owned(Vec<AlignedEdge>),
    Mapped(Mmap),
}

impl EdgeStorage {
    pub(crate) fn as_slice(&self) -> &[AlignedEdge] {
        match self {
            Self::Owned(edges) => edges,
            // The payload size and alignment were checked when opening the cache.
            Self::Mapped(map) => cast_slice(&map[16..]),
        }
    }
}

/// Load external edges from either `edges.bin` or TSV (DIAMOND/MMseqs2 BLAST6 or cached benchmark TSV).
pub fn load_external_edges(
    path: &Path,
    proteomes: &ProteomeSet,
    evalue_max: f64,
) -> Result<Vec<AlignedEdge>> {
    Ok(match open_edges(path, proteomes, evalue_max)? {
        EdgeStorage::Owned(edges) => edges,
        mapped => mapped.as_slice().to_vec(),
    })
}

pub(crate) fn open_edges(
    path: &Path,
    proteomes: &ProteomeSet,
    evalue_max: f64,
) -> Result<EdgeStorage> {
    let f = File::open(path)
        .with_context(|| format!("Failed to open edge file: {}", path.display()))?;
    // SAFETY: The edge cache is opened read-only and treated as immutable for the duration of the run;
    // when `--save-edges` may overwrite the same file, `lib.rs` copies it into owned memory first.
    let mmap = unsafe { Mmap::map(&f) }
        .with_context(|| format!("Failed to mmap edge file: {}", path.display()))?;

    if mmap.len() >= 16 && &mmap[..8] == MAGIC {
        let count = u64::from_le_bytes(mmap[8..16].try_into().unwrap()) as usize;
        let payload = &mmap[16..];
        let expected_bytes = count
            .checked_mul(std::mem::size_of::<AlignedEdge>())
            .context("Binary edge count overflow")?;
        if payload.len() != expected_bytes {
            bail!(
                "Corrupted binary edge file {}: expected {} payload bytes, got {}",
                path.display(),
                expected_bytes,
                payload.len()
            );
        }
        let edges: &[AlignedEdge] = try_cast_slice(payload)
            .map_err(|e| anyhow::anyhow!("Alignment error reading binary edges: {e}"))?;
        let n_prot = proteomes.num_proteins() as u32;
        if let Some(bad) = edges.iter().find(|e| e.u >= n_prot || e.v >= n_prot) {
            bail!(
                "Binary edge cache protein ID ({}, {}) out of bounds for {} loaded proteins",
                bad.u,
                bad.v,
                n_prot
            );
        }
        return Ok(EdgeStorage::Mapped(mmap));
    }

    load_tsv_edges(&mmap, proteomes, evalue_max).map(EdgeStorage::Owned)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TsvFormat {
    /// Benchmark cached DIAMOND format:
    /// `u v bitscore pident min_cov max_cov evalue aln_len qlen slen`
    CachedDiamond10,
    /// Built-in SW TSV format:
    /// `u v jaccard sw_score aln_len matches qlen slen orig_ident bitscore min_cov max_cov`
    CachedSw12,
    /// Standard BLAST / DIAMOND / MMseqs2 `-outfmt 6`:
    /// `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore [qlen slen]`
    Blast6,
}

#[inline]
fn parse_f64_fast(bytes: &[u8]) -> Option<f64> {
    fast_float2::parse::<f64, _>(bytes).ok()
}

#[inline]
fn parse_u32_fast(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    bytes.iter().try_fold(0u32, |acc, &b| {
        b.is_ascii_digit()
            .then(|| acc.checked_mul(10)?.checked_add((b - b'0') as u32))?
    })
}

fn next_line<'a>(data: &'a [u8], offset: &mut usize) -> Option<&'a [u8]> {
    if *offset >= data.len() {
        return None;
    }
    let end = memchr(b'\n', &data[*offset..])
        .map(|p| *offset + p)
        .unwrap_or(data.len());
    let line = data[*offset..end]
        .strip_suffix(b"\r")
        .unwrap_or(&data[*offset..end]);
    *offset = (end + 1).min(data.len());
    Some(line)
}

fn split_tabs<'a>(line: &'a [u8], out: &mut Vec<&'a [u8]>) {
    out.clear();
    let mut start = 0;
    for pos in memchr_iter(b'\t', line) {
        out.push(&line[start..pos]);
        start = pos + 1;
    }
    out.push(&line[start..]);
}

impl TsvFormat {
    /// Ignore incomplete rows and hits outside the E-value cutoff.
    fn parse_edge(
        self,
        cols: &[&[u8]],
        query: ProteinId,
        target: ProteinId,
        proteomes: &ProteomeSet,
        evalue_max: f64,
    ) -> Option<AlignedEdge> {
        let (u, v) = (query.min(target), query.max(target));
        // Cached formats store min/max coverage. BLAST6 has oriented query/target spans.
        match self {
            Self::CachedDiamond10 if cols.len() >= 10 => {
                if parse_f64_fast(cols[6])? > evalue_max {
                    return None;
                }
                Some(AlignedEdge {
                    u,
                    v,
                    score: parse_f64_fast(cols[2])? as f32,
                    aln_len: parse_u32_fast(cols[7])?,
                    cov_u: parse_f64_fast(cols[4])? as f32,
                    cov_v: parse_f64_fast(cols[5])? as f32,
                })
            }
            Self::CachedSw12 if cols.len() >= 12 => Some(AlignedEdge {
                u,
                v,
                score: parse_f64_fast(cols[9])? as f32,
                aln_len: parse_u32_fast(cols[4])?,
                cov_u: parse_f64_fast(cols[10])? as f32,
                cov_v: parse_f64_fast(cols[11])? as f32,
            }),
            Self::Blast6 if cols.len() >= 12 => {
                if parse_f64_fast(cols[10])? > evalue_max {
                    return None;
                }
                let coverage = |id, start: usize| {
                    let first = parse_u32_fast(cols[start])?;
                    let last = parse_u32_fast(cols[start + 1])?;
                    let span = first.abs_diff(last) + 1;
                    Some((span as f32 / proteomes.seq_len(id).max(1) as f32).min(1.0))
                };
                let query_cov = coverage(query, 6)?;
                let target_cov = coverage(target, 8)?;
                let (cov_u, cov_v) = if query < target {
                    (query_cov, target_cov)
                } else {
                    (target_cov, query_cov)
                };
                Some(AlignedEdge {
                    u,
                    v,
                    score: parse_f64_fast(cols[11])? as f32,
                    aln_len: parse_u32_fast(cols[3])?,
                    cov_u,
                    cov_v,
                })
            }
            _ => None,
        }
    }
}

fn load_tsv_edges(
    data: &[u8],
    proteomes: &ProteomeSet,
    evalue_max: f64,
) -> Result<Vec<AlignedEdge>> {
    // Build fast byte-slice lookup map from protein name -> ProteinId.
    // Support both exact protein_name and `Species|Gene` fallback if multi-file input is used.
    let mut name_to_id: HashMap<CompactString, ProteinId> =
        HashMap::with_capacity(proteomes.num_proteins() * 2);
    for (i, name) in proteomes.protein_names.iter().enumerate() {
        let pid = i as ProteinId;
        name_to_id.insert(name.clone(), pid);
        let sp = &proteomes.species_names[proteomes.protein_species[i] as usize];
        if !name.starts_with(sp.as_str()) {
            name_to_id.insert(format_compact!("{sp}|{name}"), pid);
        }
    }

    let lookup = |name: &[u8]| name_to_id.get(std::str::from_utf8(name).ok()?).copied();

    let mut offset = 0usize;
    let first_line = next_line(data, &mut offset).unwrap_or(&[]);
    let mut cols: Vec<&[u8]> = Vec::with_capacity(16);
    split_tabs(first_line, &mut cols);

    let (format, skip_header) = if cols.len() == 10 && cols[0] == b"u" && cols[2] == b"bitscore" {
        (TsvFormat::CachedDiamond10, true)
    } else if cols.len() == 12 && cols[0] == b"u" && cols[3] == b"sw_score" {
        (TsvFormat::CachedSw12, true)
    } else if cols.len() >= 12 {
        let is_hdr = parse_f64_fast(cols[2]).is_none();
        (TsvFormat::Blast6, is_hdr)
    } else {
        bail!(
            "Unrecognized edge TSV format ({} columns in first line). \
             Expected standard BLAST6/DIAMOND (12+ cols) or cached edge TSV.",
            cols.len()
        );
    };

    // Deduplicate undirected pairs keeping the highest bitscore / SW score.
    let mut best_map: HashMap<(u32, u32), AlignedEdge> = HashMap::new();
    if !skip_header {
        offset = 0;
    }

    while let Some(line) = next_line(data, &mut offset) {
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        split_tabs(line, &mut cols);
        let [query, target, ..] = cols.as_slice() else {
            continue;
        };
        let (Some(u), Some(v)) = (lookup(query), lookup(target)) else {
            continue;
        };
        if u == v {
            continue;
        }
        let Some(edge) = format.parse_edge(&cols, u, v, proteomes, evalue_max) else {
            continue;
        };
        let key = (edge.u, edge.v);
        best_map
            .entry(key)
            .and_modify(|cur| {
                if edge.score > cur.score {
                    *cur = edge;
                }
            })
            .or_insert(edge);
    }

    let mut edges: Vec<AlignedEdge> = best_map.into_values().collect();
    edges.sort_unstable_by_key(|e| (e.u, e.v));
    Ok(edges)
}
