//! Grow species-disjoint paths in MST order, then refine one species at a time.

mod matching;

use foldhash::{HashMap, HashMapExt};

use super::BestHits;
use crate::types::{ComponentGraph, SpeciesDistanceMatrix, SpeciesId};

/// Fixed-point scaling factor for exact integer bipartite matching (eliminates float cycling).
const WEIGHT_SCALE: f64 = 1_000_000.0;
const UNASSIGNED: usize = usize::MAX;

#[derive(Debug, Clone, Copy)]
pub struct PathParams {
    pub tau: f32,
    pub max_sweeps: usize,
}

impl Default for PathParams {
    fn default() -> Self {
        Self {
            tau: 0.25,
            max_sweeps: 15,
        }
    }
}

/// Prim MST species ordering starting from the species with the most copies (tie-broken by
/// incident cleaned edge weight and species name).
fn order_species_mst(
    species: &[SpeciesId],
    nodes_by_species: &HashMap<SpeciesId, Vec<u32>>,
    comp: &ComponentGraph,
    weights: &[f32],
    distances: &SpeciesDistanceMatrix,
    species_names: &[String],
) -> Vec<SpeciesId> {
    let mut incident: HashMap<SpeciesId, f64> = HashMap::with_capacity(species.len());
    for (index, e) in comp.edges.iter().enumerate() {
        let w = weights[index] as f64;
        if w > 0.0 {
            *incident.entry(comp.species[e.u as usize]).or_insert(0.0) += w;
            *incident.entry(comp.species[e.v as usize]).or_insert(0.0) += w;
        }
    }

    let root = *species
        .iter()
        .max_by(|&&a, &&b| {
            let ca = nodes_by_species[&a].len();
            let cb = nodes_by_species[&b].len();
            let ia = incident.get(&a).copied().unwrap_or(0.0);
            let ib = incident.get(&b).copied().unwrap_or(0.0);
            ca.cmp(&cb)
                .then_with(|| ia.total_cmp(&ib))
                .then_with(|| species_names[a as usize].cmp(&species_names[b as usize]))
        })
        .expect("component must have at least one species");

    let mut ordered = Vec::with_capacity(species.len());
    ordered.push(root);
    let mut remaining: Vec<SpeciesId> = species.iter().copied().filter(|&s| s != root).collect();

    let mut nearest = vec![f32::INFINITY; remaining.len()];
    while !remaining.is_empty() {
        let latest = *ordered.last().unwrap();
        for (&species, distance) in remaining.iter().zip(&mut nearest) {
            *distance = distance.min(distances.get(species, latest));
        }
        let best_idx = (0..remaining.len())
            .min_by(|&i, &j| {
                let (a, b) = (remaining[i], remaining[j]);
                nearest[i]
                    .total_cmp(&nearest[j])
                    .then_with(|| nodes_by_species[&b].len().cmp(&nodes_by_species[&a].len()))
                    .then_with(|| species_names[a as usize].cmp(&species_names[b as usize]))
            })
            .expect("at least one species remains");
        let chosen = remaining.swap_remove(best_idx);
        nearest.swap_remove(best_idx);
        ordered.push(chosen);
    }

    ordered
}

/// A path keeps its ID even when it temporarily has no members.
/// Matching uses compact columns for the paths that are currently available.
struct Assignments {
    path_of: Vec<usize>,
    sizes: Vec<usize>,
    available: Vec<usize>,
    column_of: Vec<usize>,
}

impl Assignments {
    fn new(nodes: usize) -> Self {
        Self {
            path_of: vec![UNASSIGNED; nodes],
            sizes: Vec::new(),
            available: Vec::new(),
            column_of: Vec::new(),
        }
    }

    /// During growth every path is available, so column and path IDs coincide.
    fn include_new_paths(&mut self) {
        let new_paths = self.available.len()..self.sizes.len();
        self.available.extend(new_paths.clone());
        self.column_of.extend(new_paths);
    }

    /// Keep previous IDs for within-species scoring. Only the sizes and columns change.
    fn exclude_species(&mut self, nodes: &[u32]) {
        for &node in nodes {
            self.sizes[self.path_of[node as usize]] -= 1;
        }
        self.available.clear();
        self.column_of.clear();
        for (path, &size) in self.sizes.iter().enumerate() {
            if size == 0 {
                self.column_of.push(UNASSIGNED);
            } else {
                self.column_of.push(self.available.len());
                self.available.push(path);
            }
        }
    }

    /// Compute matches before applying any updates. An unmatched singleton keeps its ID.
    fn place(&mut self, nodes: &[u32], comp: &ComponentGraph, weights: &[f32], tau: f32) -> bool {
        let matches = self.match_species(nodes, comp, weights, tau);
        let mut changed = false;
        for (&node, target) in nodes.iter().zip(matches) {
            let old = self.path_of[node as usize];
            let path = match target {
                Some(path) => path,
                None if old != UNASSIGNED && self.sizes[old] == 0 => old,
                None => {
                    self.sizes.push(0);
                    self.sizes.len() - 1
                }
            };
            self.path_of[node as usize] = path;
            self.sizes[path] += 1;
            changed |= old != path;
        }
        changed
    }

    /// Rows follow vertex ID order. Columns follow available path ID order.
    fn match_species(
        &self,
        nodes: &[u32],
        comp: &ComponentGraph,
        weights: &[f32],
        tau: f32,
    ) -> Vec<Option<usize>> {
        if self.available.is_empty() {
            return vec![None; nodes.len()];
        }

        let mut scores = vec![0.0f64; self.available.len()];
        let mut seen = vec![false; self.available.len()];
        let mut touched = Vec::new();
        let mut edges = Vec::new();
        for (row, &node) in nodes.iter().enumerate() {
            for (neighbor, edge) in comp.neighbors(node) {
                let weight = weights[edge];
                let path = self.path_of[neighbor as usize];
                if weight <= 0.0 || path == UNASSIGNED {
                    continue;
                }
                let col = self.column_of[path];
                if col == UNASSIGNED {
                    continue;
                }
                if !seen[col] {
                    seen[col] = true;
                    touched.push(col);
                }
                scores[col] += (weight - tau) as f64;
            }
            // Round only after summing every contribution, including negative ones.
            for col in touched.drain(..) {
                seen[col] = false;
                let profit = (std::mem::take(&mut scores[col]) * WEIGHT_SCALE).round() as i64;
                if profit > 0 {
                    edges.push((row, col, profit));
                }
            }
        }

        matching::solve(nodes.len(), self.available.len(), &edges)
            .into_iter()
            .map(|column| column.map(|col| self.available[col]))
            .collect()
    }

    fn into_paths(self) -> Vec<Vec<u32>> {
        let mut groups: HashMap<usize, Vec<u32>> = HashMap::new();
        for (node, path) in self.path_of.into_iter().enumerate() {
            groups.entry(path).or_default().push(node as u32);
        }
        let mut paths: Vec<_> = groups.into_values().filter(|p| p.len() >= 2).collect();
        paths.sort_unstable_by_key(|p| p[0]);
        paths
    }
}

/// Return paths of at least two local vertices, with at most one vertex per species.
pub fn extract_paths(
    comp: &ComponentGraph,
    cleaned_w: &[f32],
    sp_dist: &SpeciesDistanceMatrix,
    species_names: &[String],
    params: &PathParams,
) -> Vec<Vec<u32>> {
    with_best(
        comp,
        &BestHits::new(comp),
        cleaned_w,
        sp_dist,
        species_names,
        params,
    )
}

pub(super) fn with_best(
    comp: &ComponentGraph,
    best: &BestHits,
    cleaned_w: &[f32],
    sp_dist: &SpeciesDistanceMatrix,
    species_names: &[String],
    params: &PathParams,
) -> Vec<Vec<u32>> {
    let mut nodes_by_species: HashMap<SpeciesId, Vec<u32>> = HashMap::new();
    for (node, &species) in comp.species.iter().enumerate() {
        nodes_by_species
            .entry(species)
            .or_default()
            .push(node as u32);
    }
    if nodes_by_species.len() < 2 {
        return Vec::new();
    }
    let mut species: Vec<_> = nodes_by_species.keys().copied().collect();
    species.sort_unstable();
    let order = order_species_mst(
        &species,
        &nodes_by_species,
        comp,
        cleaned_w,
        sp_dist,
        species_names,
    );
    // Only matching uses competition. Ordering and group merging retain Witness weights.
    let weights: Vec<_> = comp
        .edges
        .iter()
        .zip(cleaned_w)
        .map(|(e, &w)| {
            let s = e.raw_score;
            if w <= 0.0 || s <= 0.0 || comp.species[e.u as usize] == comp.species[e.v as usize] {
                return 0.0;
            }
            w * ((s / best.get(e.u, e.v)) * (s / best.get(e.v, e.u)))
        })
        .collect();
    let mut assignments = Assignments::new(comp.num_nodes());
    for id in order {
        assignments.include_new_paths();
        assignments.place(&nodes_by_species[&id], comp, &weights, params.tau);
    }

    // Refine species in decreasing copy count until a complete sweep makes no changes.
    species.sort_by(|&a, &b| {
        nodes_by_species[&b]
            .len()
            .cmp(&nodes_by_species[&a].len())
            .then_with(|| species_names[a as usize].cmp(&species_names[b as usize]))
    });
    for _ in 0..params.max_sweeps {
        let mut changed = false;
        for id in &species {
            let nodes = &nodes_by_species[id];
            assignments.exclude_species(nodes);
            changed |= assignments.place(nodes, comp, &weights, params.tau);
        }
        if !changed {
            break;
        }
    }
    assignments.into_paths()
}
