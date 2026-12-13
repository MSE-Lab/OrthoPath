use std::cmp::Ordering;
use std::collections::BinaryHeap;

use foldhash::{HashMap, HashMapExt, HashSet, HashSetExt};

use super::BestHits;
use crate::types::{ComponentGraph, OrthologPair, SpeciesDistanceMatrix, SpeciesId};

#[derive(Debug, Clone, Copy)]
pub struct MergeParams {
    /// Base relative cohesion threshold (`theta_0`) at zero species overlap.
    pub min_ratio: f32,
    /// Exponent governing the log-distance merge budget `theta_0^(1 / (1 + rho^p))`.
    pub depth_pow: f32,
}

impl Default for MergeParams {
    fn default() -> Self {
        Self {
            min_ratio: 0.14,
            depth_pow: 4.0,
        }
    }
}

/// One reassembled orthogroup inside a connected component, preserving links to its constituent paths.
#[derive(Debug, Clone)]
pub struct ComponentCluster {
    pub members: Vec<u32>,
    /// Indices into the component's input `paths` slice.
    pub local_path_indices: Vec<usize>,
}

#[derive(Debug, Clone, Copy, Default)]
struct LinkStats {
    clean_sum: f64,
    positive_count: u32,
}

impl LinkStats {
    #[inline]
    fn add_assign(&mut self, other: LinkStats) {
        self.clean_sum += other.clean_sum;
        self.positive_count += other.positive_count;
    }
}

#[derive(Debug, Clone, Copy)]
struct MergeCandidate {
    score: f32,
    a: usize,
    b: usize,
    version_a: u32,
    version_b: u32,
}

impl PartialEq for MergeCandidate {
    fn eq(&self, other: &Self) -> bool {
        self.score.to_bits() == other.score.to_bits() && self.a == other.a && self.b == other.b
    }
}
impl Eq for MergeCandidate {}

impl PartialOrd for MergeCandidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MergeCandidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.score
            .total_cmp(&other.score)
            .then_with(|| other.a.cmp(&self.a))
            .then_with(|| other.b.cmp(&self.b))
    }
}

#[inline]
fn merge_score(
    left: &Cluster,
    right: &Cluster,
    link: LinkStats,
    root_span: f32,
    params: &MergeParams,
) -> Option<f32> {
    if link.positive_count == 0 {
        return None;
    }
    let rho = if root_span > 0.0 && has_species_overlap(&left.species, &right.species) {
        (left.span.min(right.span) / root_span).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mean = (link.clean_sum / link.positive_count as f64) as f32;
    let density =
        link.positive_count as f32 / (left.group.members.len() * right.group.members.len()) as f32;
    let strength = mean * density.sqrt();
    let combined = (left.cohesion() * right.cohesion()).sqrt();
    let reference = if combined > 0.0 { combined } else { 0.5 };
    let q = strength / reference;
    // Log-distance merge budget: deeper species overlap requires proportionally stronger cohesion.
    let limit = params
        .min_ratio
        .powf(1.0 / (1.0 + rho.powf(params.depth_pow)));
    (q >= limit).then_some(q)
}

#[inline]
fn has_species_overlap(sa: &[SpeciesId], sb: &[SpeciesId]) -> bool {
    let (mut i, mut j) = (0, 0);
    while i < sa.len() && j < sb.len() {
        if sa[i] == sb[j] {
            return true;
        } else if sa[i] < sb[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    false
}

fn species_span(spp: &[SpeciesId], sp_dist: &SpeciesDistanceMatrix) -> f32 {
    let mut span = 0.0f32;
    for (i, &a) in spp.iter().enumerate() {
        for &b in &spp[i + 1..] {
            span = span.max(sp_dist.get(a, b));
        }
    }
    span
}

/// Evidence linking a single unassigned vertex to one path, scored by the same
/// relative cohesion formula `Q({u}, P) = mean(w') * sqrt(k / |P|) / c_P >= theta_0`
/// used for cluster merging at zero species overlap (`rho = 0`).
#[derive(Clone, Default)]
struct Attachment {
    sum: f64,
    count: usize,
}

impl Attachment {
    fn score(self, size: usize, cohesion: f32) -> f32 {
        if self.count == 0 {
            return 0.0;
        }
        let mean = (self.sum / self.count as f64) as f32;
        let strength = mean * (self.count as f32 / size as f32).sqrt();
        let reference = if cohesion > 0.0 { cohesion } else { 0.5 };
        strength / reference
    }
}

/// Score all unassigned vertices against original paths first, then commit in a batch
/// so singleton attachment is invariant to input protein order.
fn attach_leftover_singletons(
    comp: &ComponentGraph,
    cleaned_w: &[f32],
    params: &MergeParams,
    owner: &mut [usize],
    groups: &mut [ComponentCluster],
) {
    let mut within_sum = vec![0.0f64; groups.len()];
    let mut within_count = vec![0u32; groups.len()];
    for (i, edge) in comp.edges.iter().enumerate() {
        let a = owner[edge.u as usize];
        let b = owner[edge.v as usize];
        if a != usize::MAX && a == b {
            let clean = cleaned_w[i];
            if clean > 0.0 {
                within_sum[a] += clean as f64;
                within_count[a] += 1;
            }
        }
    }
    let path_cohesion: Vec<f32> = within_sum
        .into_iter()
        .zip(within_count)
        .map(|(s, c)| if c > 0 { (s / c as f64) as f32 } else { 0.5 })
        .collect();

    let mut pending = Vec::new();
    let mut support = vec![Attachment::default(); groups.len()];
    let mut touched = Vec::new();
    for v in 0..comp.num_nodes() {
        if owner[v] != usize::MAX {
            continue;
        }
        for (u, edge) in comp.neighbors(v as u32) {
            let id = owner[u as usize];
            let clean = cleaned_w[edge];
            if id == usize::MAX || clean <= 0.0 {
                continue;
            }
            let link = &mut support[id];
            if link.count == 0 {
                touched.push(id);
            }
            link.count += 1;
            link.sum += clean as f64;
        }

        let mut best = None;
        let mut best_score = 0.0;
        for id in touched.drain(..) {
            let score =
                std::mem::take(&mut support[id]).score(groups[id].members.len(), path_cohesion[id]);
            if score > best_score || (score == best_score && best.is_some_and(|b| id < b)) {
                best_score = score;
                best = Some(id);
            }
        }
        if let Some(id) = best
            && best_score >= params.min_ratio
        {
            pending.push((v, id));
        }
    }
    for (v, id) in pending {
        groups[id].members.push(v as u32);
        owner[v] = id;
    }
}

/// Mutable state for one cluster. Its position in the vector is its stable heap ID.
struct Cluster {
    group: ComponentCluster,
    species: Vec<SpeciesId>,
    span: f32,
    within_sum: f64,
    within_count: u32,
    neighbors: HashMap<usize, LinkStats>,
    version: u32,
}

impl Cluster {
    fn new(
        group: ComponentCluster,
        comp: &ComponentGraph,
        distances: &SpeciesDistanceMatrix,
    ) -> Self {
        let mut species: Vec<_> = group
            .members
            .iter()
            .map(|&u| comp.species[u as usize])
            .collect();
        species.sort_unstable();
        species.dedup();
        Self {
            group,
            span: species_span(&species, distances),
            species,
            within_sum: 0.0,
            within_count: 0,
            neighbors: HashMap::new(),
            version: 0,
        }
    }

    fn cohesion(&self) -> f32 {
        (self.within_sum / self.within_count.max(1) as f64) as f32
    }

    fn absorb(&mut self, other: &mut Self, distances: &SpeciesDistanceMatrix) {
        // Invalidate queued scores for both endpoints, including the retired cluster.
        self.version += 1;
        other.version += 1;
        // Only original within-path edges contribute to cohesion, never merge bridges.
        self.within_sum += other.within_sum;
        self.within_count += other.within_count;
        self.group
            .members
            .extend(std::mem::take(&mut other.group.members));
        self.group
            .local_path_indices
            .extend(std::mem::take(&mut other.group.local_path_indices));
        self.species.extend(std::mem::take(&mut other.species));
        self.species.sort_unstable();
        self.species.dedup();
        self.span = species_span(&self.species, distances);
    }
}

/// Store both directions so a merge only needs to visit the removed cluster's neighbors.
fn connect(clusters: &mut [Cluster], a: usize, b: usize, link: LinkStats) {
    clusters[a].neighbors.entry(b).or_default().add_assign(link);
    clusters[b].neighbors.entry(a).or_default().add_assign(link);
}

fn build_cluster_graph(
    comp: &ComponentGraph,
    cleaned_w: &[f32],
    owner: &[usize],
    clusters: &mut [Cluster],
) {
    for (i, edge) in comp.edges.iter().enumerate() {
        let a = owner[edge.u as usize];
        let b = owner[edge.v as usize];
        if a == usize::MAX || b == usize::MAX {
            continue;
        }
        let clean = cleaned_w[i];
        if clean <= 0.0 {
            continue;
        }
        if a == b {
            clusters[a].within_sum += clean as f64;
            clusters[a].within_count += 1;
        } else {
            let link = LinkStats {
                clean_sum: clean as f64,
                positive_count: 1,
            };
            connect(clusters, a, b, link);
        }
    }
}

fn merge_clusters(
    clusters: &mut [Cluster],
    distances: &SpeciesDistanceMatrix,
    params: &MergeParams,
) {
    let root_span = distances.dist.iter().copied().fold(0.0f32, f32::max);
    let mut heap = BinaryHeap::new();
    let enqueue = |heap: &mut BinaryHeap<_>, clusters: &[Cluster], i: usize, j: usize, link| {
        let (a, b) = (i.min(j), i.max(j));
        let (left, right) = (&clusters[a], &clusters[b]);
        if let Some(score) = merge_score(left, right, link, root_span, params) {
            heap.push(MergeCandidate {
                score,
                a,
                b,
                version_a: left.version,
                version_b: right.version,
            });
        }
    };
    for (i, cluster) in clusters.iter().enumerate() {
        for (&j, &link) in &cluster.neighbors {
            if i < j {
                enqueue(&mut heap, clusters, i, j, link);
            }
        }
    }

    while let Some(candidate) = heap.pop() {
        let (a, b) = (candidate.a, candidate.b);
        // Every queued pair has a < b, so the lower ID always survives.
        let [left, right] = clusters
            .get_disjoint_mut([a, b])
            .expect("distinct cluster IDs");
        if candidate.version_a != left.version || candidate.version_b != right.version {
            continue;
        }
        left.absorb(right, distances);
        left.neighbors.remove(&b);
        right.neighbors.remove(&a);
        for (k, link) in std::mem::take(&mut right.neighbors) {
            clusters[k].neighbors.remove(&b);
            connect(clusters, a, k, link);
        }
        for (&k, &link) in &clusters[a].neighbors {
            enqueue(&mut heap, clusters, a, k, link);
        }
    }
}

/// Attach unassigned proteins, then merge related paths while retaining their original IDs.
pub fn merge_tributaries(
    comp: &ComponentGraph,
    cleaned_w: &[f32],
    paths: &[Vec<u32>],
    sp_dist: &SpeciesDistanceMatrix,
    params: &MergeParams,
) -> Vec<ComponentCluster> {
    if paths.is_empty() {
        return Vec::new();
    }
    let mut owner = vec![usize::MAX; comp.num_nodes()];
    let mut groups = Vec::with_capacity(paths.len());
    for (id, path) in paths.iter().enumerate() {
        for &u in path {
            owner[u as usize] = id;
        }
        groups.push(ComponentCluster {
            members: path.clone(),
            local_path_indices: vec![id],
        });
    }

    attach_leftover_singletons(comp, cleaned_w, params, &mut owner, &mut groups);
    if groups.len() > 1 {
        let mut clusters: Vec<_> = groups
            .into_iter()
            .map(|group| Cluster::new(group, comp, sp_dist))
            .collect();
        build_cluster_graph(comp, cleaned_w, &owner, &mut clusters);
        drop(owner);
        merge_clusters(&mut clusters, sp_dist, params);
        groups = clusters.into_iter().map(|cluster| cluster.group).collect();
    }
    groups.retain_mut(|group| {
        group.members.sort_unstable();
        group.members.dedup();
        group.local_path_indices.sort_unstable();
        group.members.len() >= 2
    });
    groups
}

/// Union of path pairs, reciprocal best hits (including ties), and co-orthologs.
pub fn extract_ortholog_pairs(
    comp: &ComponentGraph,
    cleaned_w: &[f32],
    paths: &[Vec<u32>],
) -> Vec<OrthologPair> {
    pairs_with_best(comp, &BestHits::new(comp), cleaned_w, paths)
}

pub(super) fn pairs_with_best(
    comp: &ComponentGraph,
    best: &BestHits,
    cleaned_w: &[f32],
    paths: &[Vec<u32>],
) -> Vec<OrthologPair> {
    let cn = comp.num_nodes();
    let mut seen: HashSet<u64> = HashSet::new();
    let mut pairs: Vec<OrthologPair> = Vec::new();

    let mut push_pair = |a: u32, b: u32| {
        if comp.species[a as usize] == comp.species[b as usize] {
            return;
        }
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let key = ((lo as u64) << 32) | (hi as u64);
        if seen.insert(key) {
            let w = comp
                .find_edge(lo, hi)
                .map(|ei| cleaned_w[ei])
                .unwrap_or(0.0);
            let ga = comp.global_ids[lo as usize];
            let gb = comp.global_ids[hi as usize];
            pairs.push(OrthologPair {
                u: ga.min(gb),
                v: ga.max(gb),
                weight: w,
            });
        }
    };

    let mut owner = vec![usize::MAX; cn];
    for (index, path) in paths.iter().enumerate() {
        for (i, &u) in path.iter().enumerate() {
            owner[u as usize] = index;
            for &v in &path[i + 1..] {
                push_pair(u, v);
            }
        }
    }

    // Each path contains at most one protein per species. A positive
    // duplication edge identifies the pivot directly, even for unassigned u.
    for edge in &comp.edges {
        let species = comp.species[edge.u as usize];
        if edge.raw_score <= 0.0 {
            continue;
        }
        if species != comp.species[edge.v as usize] {
            if edge.raw_score == best.get(edge.u, edge.v)
                && edge.raw_score == best.get(edge.v, edge.u)
            {
                push_pair(edge.u, edge.v);
            }
            continue;
        }
        for (u, pivot) in [(edge.u, edge.v), (edge.v, edge.u)] {
            let target = owner[pivot as usize];
            if target == usize::MAX || target == owner[u as usize] {
                continue;
            }
            for &v in &paths[target] {
                if comp.species[v as usize] == species {
                    continue;
                }
                let score = comp
                    .find_edge(pivot, v)
                    .map(|i| comp.edges[i].raw_score)
                    .unwrap_or(0.0);
                if edge.raw_score >= score.max(best.get(u, v)) {
                    push_pair(u, v);
                }
            }
        }
    }

    pairs
}
