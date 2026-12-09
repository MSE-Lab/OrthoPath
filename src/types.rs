use bytemuck::{Pod, Zeroable};
use compact_str::CompactString;
use serde::Serialize;

/// Compact protein identifier (supports up to 4B proteins).
pub type ProteinId = u32;

/// Compact species identifier (supports up to 65K species).
pub type SpeciesId = u16;

/// Minimal path-halving disjoint-set union (`u32` indices).
pub(crate) struct UnionFind {
    parent: Vec<u32>,
}

impl UnionFind {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
        }
    }

    pub(crate) fn with_capacity(cap: usize) -> Self {
        Self {
            parent: Vec::with_capacity(cap),
        }
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.parent.len()
    }

    #[inline]
    pub(crate) fn new_set(&mut self) -> usize {
        let id = self.parent.len();
        self.parent.push(id as u32);
        id
    }

    #[inline]
    pub(crate) fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] as usize != x {
            let p = self.parent[x] as usize;
            let gp = self.parent[p];
            self.parent[x] = gp;
            x = gp as usize;
        }
        x
    }

    #[inline]
    pub(crate) fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra < rb {
            self.parent[rb] = ra as u32;
        } else if rb < ra {
            self.parent[ra] = rb as u32;
        }
    }
}

/// Flat contiguous arena storing all loaded proteomes for cache-friendly access.
#[derive(Debug, Clone)]
pub struct ProteomeSet {
    pub species_names: Vec<String>,
    /// Inline-optimized protein IDs (`<= 24` bytes stored without heap allocation).
    pub protein_names: Vec<CompactString>,
    pub protein_species: Vec<SpeciesId>,
    /// Contiguous uppercase ASCII amino-acid sequences (no '*', no whitespace).
    pub seq_buf: Vec<u8>,
    /// Cumulative cleaned lengths, also used as offsets when residues are retained.
    pub seq_offsets: Vec<usize>,
}

impl ProteomeSet {
    #[inline]
    pub fn num_species(&self) -> usize {
        self.species_names.len()
    }

    #[inline]
    pub fn num_proteins(&self) -> usize {
        self.protein_names.len()
    }

    #[inline]
    pub fn seq(&self, id: ProteinId) -> &[u8] {
        let i = id as usize;
        &self.seq_buf[self.seq_offsets[i]..self.seq_offsets[i + 1]]
    }

    #[inline]
    pub fn seq_len(&self, id: ProteinId) -> u32 {
        let i = id as usize;
        (self.seq_offsets[i + 1] - self.seq_offsets[i]) as u32
    }

    #[inline]
    pub fn species_of(&self, id: ProteinId) -> SpeciesId {
        self.protein_species[id as usize]
    }

    /// Keep lengths available for normalization after the last residue lookup.
    pub(crate) fn release_residues(&mut self) {
        self.seq_buf = Vec::new();
    }

    /// Release both residues and lengths.
    pub fn release_sequences(&mut self) {
        self.release_residues();
        self.seq_offsets = Vec::new();
    }
}

/// Candidate protein pair produced by k-mer indexing before SW refinement.
#[derive(Debug, Clone, Copy)]
pub struct CandidatePair {
    pub u: ProteinId,
    pub v: ProteinId,
    pub jaccard: f32,
}

/// Compact 24-byte aligned similarity edge (zero-copy serializable via bytemuck).
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct AlignedEdge {
    pub u: u32,
    pub v: u32,
    /// Local alignment score (SW best_score or external BLAST/DIAMOND bitscore),
    /// or Jaccard similarity when `--no-refine` is enabled.
    pub score: f32,
    /// Alignment length in residues (0 when `--no-refine`).
    pub aln_len: u32,
    pub cov_u: f32,
    pub cov_v: f32,
}

/// Self-induced evolutionary distance matrix derived from species-pair RBH medians.
#[derive(Debug, Clone)]
pub struct SpeciesDistanceMatrix {
    pub num_species: usize,
    /// Row-major `num_species x num_species` matrix of distances normalized by species self scores.
    pub dist: Vec<f32>,
    /// Row-major `num_species x num_species` matrix of RBH medians `M_AB` (0.0 if absent).
    pub rbh_medians: Vec<f32>,
}

impl SpeciesDistanceMatrix {
    #[inline]
    pub fn get(&self, a: SpeciesId, b: SpeciesId) -> f32 {
        if a == b {
            return 0.0;
        }
        self.dist[a as usize * self.num_species + b as usize]
    }
}

/// Undirected weighted edge inside a local connected component.
#[derive(Debug, Clone, Copy)]
pub struct ComponentEdge {
    pub u: u32,
    pub v: u32,
    /// Length- and dual-coverage-normalized raw score `s_uv`.
    pub raw_score: f32,
    /// Species-RBH-normalized weight `w_uv`.
    pub norm_weight: f32,
}

/// Local CSR graph for a single connected component (local vertex ids `0..n`).
#[derive(Debug, Clone)]
pub struct ComponentGraph {
    /// Mapping from local vertex id `0..n` to global `ProteinId`.
    pub global_ids: Vec<ProteinId>,
    /// Species of each local vertex.
    pub species: Vec<SpeciesId>,
    /// Undirected edge list (`u < v`).
    pub edges: Vec<ComponentEdge>,
    /// CSR row pointers (length `n + 1`).
    pub row_ptr: Vec<usize>,
    /// CSR neighbor local vertex ids.
    pub col_idx: Vec<u32>,
    /// CSR index into `edges` for each directed incidence entry.
    pub edge_idx: Vec<u32>,
}

impl ComponentGraph {
    /// Build sorted adjacency rows from undirected edges with local vertex IDs.
    /// Ignore self-loops and keep the strongest edge per pair. Ties keep the first sorted hit.
    ///
    /// # Panics
    /// Panics if the vertex arrays differ in length or a non-loop endpoint is out of bounds.
    pub fn from_edges(
        global_ids: Vec<ProteinId>,
        species: Vec<SpeciesId>,
        mut edges: Vec<ComponentEdge>,
    ) -> Self {
        let n = global_ids.len();
        assert_eq!(species.len(), n);
        edges.retain(|edge| edge.u != edge.v);
        for edge in &mut edges {
            if edge.u > edge.v {
                std::mem::swap(&mut edge.u, &mut edge.v);
            }
        }
        edges.sort_unstable_by_key(|e| (e.u, e.v));
        edges.dedup_by(|next, kept| {
            if (next.u, next.v) != (kept.u, kept.v) {
                return false;
            }
            if next.norm_weight > kept.norm_weight {
                *kept = *next;
            }
            true
        });
        edges.shrink_to_fit();

        let mut row_ptr = vec![0; n + 1];
        for edge in &edges {
            row_ptr[edge.u as usize + 1] += 1;
            row_ptr[edge.v as usize + 1] += 1;
        }
        for i in 0..n {
            row_ptr[i + 1] += row_ptr[i];
        }

        // Sorted (u, v) pairs visit smaller neighbors first, then larger ones in order.
        let mut col_idx = vec![0; row_ptr[n]];
        let mut edge_idx = vec![0; row_ptr[n]];
        let mut cursor = row_ptr[..n].to_vec();
        for (i, edge) in edges.iter().enumerate() {
            for (u, v) in [(edge.u, edge.v), (edge.v, edge.u)] {
                let pos = &mut cursor[u as usize];
                col_idx[*pos] = v;
                edge_idx[*pos] = i as u32;
                *pos += 1;
            }
        }
        Self {
            global_ids,
            species,
            edges,
            row_ptr,
            col_idx,
            edge_idx,
        }
    }

    #[inline]
    pub fn num_nodes(&self) -> usize {
        self.global_ids.len()
    }

    #[inline]
    pub fn num_edges(&self) -> usize {
        self.edges.len()
    }

    /// Iterate `(neighbor_local_id, edge_index)` adjacent to local vertex `u`.
    #[inline]
    pub fn neighbors(&self, u: u32) -> impl Iterator<Item = (u32, usize)> + '_ {
        let start = self.row_ptr[u as usize];
        let end = self.row_ptr[u as usize + 1];
        self.col_idx[start..end]
            .iter()
            .zip(&self.edge_idx[start..end])
            .map(|(&nb, &ei)| (nb, ei as usize))
    }

    /// O(log deg) lookup of edge index between local vertices `u` and `v`.
    #[inline]
    pub fn find_edge(&self, u: u32, v: u32) -> Option<usize> {
        if u == v {
            return None;
        }
        let start = self.row_ptr[u as usize];
        let end = self.row_ptr[u as usize + 1];
        self.col_idx[start..end]
            .binary_search(&v)
            .ok()
            .map(|pos| self.edge_idx[start + pos] as usize)
    }
}

/// Species-disjoint ortholog backbone path (at most 1 gene per species).
#[derive(Debug, Clone, Serialize)]
pub struct OrthologPath {
    pub id: usize,
    pub orthogroup_id: Option<usize>,
    pub members: Vec<ProteinId>,
}

/// Root-level orthogroup formed by reassembling post-root tributary paths.
#[derive(Debug, Clone, Serialize)]
pub struct Orthogroup {
    pub id: usize,
    pub members: Vec<ProteinId>,
    pub path_ids: Vec<usize>,
}

/// Pairwise ortholog link (used for `--emit-pairs` and `--strict-pairwise`).
#[derive(Debug, Clone, Copy)]
pub struct OrthologPair {
    pub u: ProteinId,
    pub v: ProteinId,
    pub weight: f32,
}

/// Final inference outputs across all connected components.
#[derive(Debug, Clone)]
pub struct InferenceResult {
    pub species_distances: SpeciesDistanceMatrix,
    pub paths: Vec<OrthologPath>,
    pub orthogroups: Vec<Orthogroup>,
    pub pairs: Vec<OrthologPair>,
    pub num_aligned_edges: usize,
    pub num_components: usize,
}
