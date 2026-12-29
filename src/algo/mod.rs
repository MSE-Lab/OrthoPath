pub mod paths;
pub mod reassemble;
pub mod witness;

use std::cmp::Reverse;

use indicatif::ProgressBar;
use rayon::prelude::*;

use self::paths::PathParams;
use self::reassemble::{ComponentCluster, MergeParams, merge_tributaries};
use self::witness::{WitnessParams, reweight_edges};
use crate::cli::Cli;
use crate::graph::Graph;
use crate::types::{
    ComponentGraph, InferenceResult, Orthogroup, OrthologPair, OrthologPath, ProteomeSet,
    SpeciesDistanceMatrix,
};

/// Maximum raw score per protein and target species, shared by matching and pair output.
struct BestHits {
    species: Vec<usize>,
    scores: Vec<f32>,
    width: usize,
}

impl BestHits {
    fn new(comp: &ComponentGraph) -> Self {
        use foldhash::{HashMap, HashMapExt};
        let mut columns = HashMap::new();
        let species: Vec<_> = comp
            .species
            .iter()
            .map(|&sp| {
                let next = columns.len();
                *columns.entry(sp).or_insert(next)
            })
            .collect();
        let width = columns.len();
        let mut scores = vec![0.0_f32; comp.num_nodes() * width];
        for e in &comp.edges {
            let (u, v) = (e.u as usize, e.v as usize);
            if species[u] != species[v] {
                for i in [u * width + species[v], v * width + species[u]] {
                    scores[i] = scores[i].max(e.raw_score);
                }
            }
        }
        Self {
            species,
            scores,
            width,
        }
    }

    fn get(&self, u: u32, v: u32) -> f32 {
        self.scores[u as usize * self.width + self.species[v as usize]]
    }
}

struct ComponentSolution {
    paths: Vec<Vec<u32>>,
    clusters: Vec<ComponentCluster>,
    pairs: Vec<OrthologPair>,
}

/// Approximate super-linear work weight for solving one connected component.
pub(crate) fn component_work(comp: &crate::types::ComponentGraph) -> u64 {
    let n = comp.num_nodes() as u64;
    let e = comp.num_edges() as u64;
    n.saturating_mul(n).saturating_add(e).max(1)
}

/// Each component is solved independently. Only the final numbering depends on other components.
pub(crate) fn solve(
    cli: &Cli,
    proteomes: &ProteomeSet,
    graph: Graph,
    progress: &ProgressBar,
) -> InferenceResult {
    let witness = WitnessParams {
        delta: cli.delta,
        lambda: cli.lambda,
        strict_pairwise: cli.strict_pairwise,
        alpha: cli.alpha,
        root_floor: cli.root_floor,
        shallow_scale: cli.shallow_scale,
    };
    let path = PathParams {
        tau: cli.tau,
        max_sweeps: cli.max_sweeps,
    };
    let merge = MergeParams {
        min_ratio: cli.min_ratio,
        depth_pow: cli.depth_pow,
    };

    let solutions = graph
        .components
        .into_par_iter()
        .map(|comp| {
            let work = component_work(&comp);
            let weights = reweight_edges(&comp, &graph.distances, &witness);
            let best = BestHits::new(&comp);
            let mut paths = paths::with_best(
                &comp,
                &best,
                &weights,
                &graph.distances,
                &proteomes.species_names,
                &path,
            );
            let mut clusters = if cli.strict_pairwise {
                // Each backbone path forms its own group in strict mode.
                paths
                    .iter()
                    .enumerate()
                    .map(|(i, members)| ComponentCluster {
                        members: members.clone(),
                        local_path_indices: vec![i],
                    })
                    .collect()
            } else {
                merge_tributaries(&comp, &weights, &paths, &graph.distances, &merge)
            };
            let pairs = if cli.wants_pairs() {
                reassemble::pairs_with_best(&comp, &best, &weights, &paths)
            } else {
                Vec::new()
            };

            // Convert local vertices once, while the component's ID map is still available.
            for members in paths
                .iter_mut()
                .chain(clusters.iter_mut().map(|c| &mut c.members))
            {
                for id in members.iter_mut() {
                    *id = comp.global_ids[*id as usize];
                }
                members.sort_unstable();
            }
            progress.inc(work);
            ComponentSolution {
                paths,
                clusters,
                pairs,
            }
        })
        .collect();

    assemble(proteomes, graph.distances, graph.num_edges, solutions)
}

fn assemble(
    proteomes: &ProteomeSet,
    species_distances: SpeciesDistanceMatrix,
    num_aligned_edges: usize,
    solutions: Vec<ComponentSolution>,
) -> InferenceResult {
    let num_components = solutions.len();
    let mut paths = Vec::new();
    let mut orthogroups = Vec::new();
    let mut pairs = Vec::new();
    for solution in solutions {
        let base = paths.len();
        for members in solution.paths {
            paths.push(OrthologPath {
                id: paths.len(),
                orthogroup_id: None,
                members,
            });
        }
        for cluster in solution.clusters {
            let mut path_ids = cluster.local_path_indices;
            for id in &mut path_ids {
                *id += base;
            }
            orthogroups.push(Orthogroup {
                id: orthogroups.len(),
                members: cluster.members,
                path_ids,
            });
        }
        pairs.extend(solution.pairs);
    }

    // Stable ties retain component order. The first member is the smallest global protein ID.
    let member_key = |members: &[u32]| {
        (
            Reverse(members.len()),
            &proteomes.protein_names[members[0] as usize],
        )
    };
    orthogroups.sort_by_key(|group| member_key(&group.members));
    for (id, group) in orthogroups.iter_mut().enumerate() {
        group.id = id;
        for path in group.path_ids.drain(..) {
            paths[path].orthogroup_id = Some(id);
        }
    }

    // Rebuild each group's path IDs in final order, reusing the drained vectors.
    paths.sort_by_key(|p| {
        (
            p.orthogroup_id.unwrap_or(usize::MAX),
            member_key(&p.members),
        )
    });
    for (id, path) in paths.iter_mut().enumerate() {
        path.id = id;
        if let Some(group) = path.orthogroup_id {
            orthogroups[group].path_ids.push(id);
        }
    }
    pairs.sort_unstable_by_key(|p| (p.u, p.v));
    InferenceResult {
        species_distances,
        paths,
        orthogroups,
        pairs,
        num_aligned_edges,
        num_components,
    }
}
