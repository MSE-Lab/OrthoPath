use orthopath::algo::paths::{PathParams, extract_paths};
use orthopath::algo::reassemble::{MergeParams, extract_ortholog_pairs, merge_tributaries};
use orthopath::algo::witness::{WitnessParams, reweight_edges};
use orthopath::graph::align::{AlignParams, align_pairs_parasail};
use orthopath::graph::normalize::{NormParams, build_components};
use orthopath::types::{
    ComponentEdge, ComponentGraph, ProteomeSet, SpeciesDistanceMatrix, SpeciesId,
};

fn build_local_csr(
    species: Vec<SpeciesId>,
    edges_raw: Vec<(u32, u32, f32, f32)>,
) -> ComponentGraph {
    let ids = (0..species.len() as u32).collect();
    let edges = edges_raw
        .into_iter()
        .map(|(u, v, raw_score, norm_weight)| ComponentEdge {
            u,
            v,
            raw_score,
            norm_weight,
        })
        .collect();
    ComponentGraph::from_edges(ids, species, edges)
}

#[test]
fn component_rows_are_sorted_and_keep_the_strongest_duplicate() {
    let graph = build_local_csr(
        vec![0, 1, 2, 3],
        vec![
            (2, 3, 1.0, 0.1),
            (2, 1, 2.0, 0.4),
            (0, 2, 3.0, 0.2),
            (1, 2, 4.0, 0.3),
        ],
    );
    assert_eq!(graph.num_edges(), 3);
    let neighbors: Vec<_> = graph.neighbors(2).map(|(v, _)| v).collect();
    assert_eq!(neighbors, [0, 1, 3]);
    let index = graph.find_edge(1, 2).unwrap();
    assert_eq!(graph.find_edge(2, 1), Some(index));
    assert_eq!(graph.edges[index].raw_score, 2.0);
    assert_eq!(graph.edges[index].norm_weight, 0.4);
}

/// Test 1: 3-species 6-gene paralog crossover untangling via SeqGrow_MST + Hungarian Sweep.
/// Even when noisy cross-edge (H1, M2)=0.92 exceeds true edge (H1, M1)=0.90,
/// the solver recovers the two exact parallel lineages {H1, M1, F1} and {H2, M2, F2}.
#[test]
fn test_seqgrow_mst_untangles_paralog_crossover() {
    // Nodes: 0=H1, 1=H2, 2=M1, 3=M2, 4=F1, 5=F2
    // Species: 0=Human, 1=Mouse, 2=Fish
    let species = vec![0, 0, 1, 1, 2, 2];
    let edges = vec![
        // True lineage 1
        (0, 2, 0.90, 0.90),
        (2, 4, 0.85, 0.85),
        (0, 4, 0.80, 0.80),
        // True lineage 2
        (1, 3, 0.88, 0.88),
        (3, 5, 0.82, 0.82),
        (1, 5, 0.78, 0.78),
        // Noisy cross edges (0.92 > 0.90 fools greedy!)
        (0, 3, 0.92, 0.92),
        (3, 4, 0.40, 0.40),
        (1, 2, 0.30, 0.30),
        (2, 5, 0.28, 0.28),
    ];
    let comp = build_local_csr(species, edges);
    let cleaned_w: Vec<f32> = comp.edges.iter().map(|e| e.norm_weight).collect();

    let sp_dist = SpeciesDistanceMatrix {
        num_species: 3,
        dist: vec![0.0, 0.20, 0.65, 0.20, 0.0, 0.65, 0.65, 0.65, 0.0],
        rbh_medians: vec![1.0; 9],
    };
    let sp_names = vec!["Human".into(), "Mouse".into(), "Fish".into()];

    let paths = extract_paths(
        &comp,
        &cleaned_w,
        &sp_dist,
        &sp_names,
        &PathParams::default(),
    );
    assert_eq!(paths.len(), 2);
    assert_eq!(paths[0], vec![0, 2, 4]);
    assert_eq!(paths[1], vec![1, 3, 5]);
}

/// Test 2: Full 4-species end-to-end evolutionary separation:
/// OG-1 has a vertebrate 2R WGD (H1a/H1b, M1a/M1b, Z1a/Z1b) converging to single Fly outgroup O1.
/// OG-2 is an ancient pre-root paralog (H2, M2, Z2, O2) with weak cross-OG bridges to OG-1.
/// Verifies:
///   - Stage 1 preserves 2R WGD edges (H1a, M1b) while crushing pre-root edges (H1b, M2) >100x.
///   - Stage 2 extracts 3 clean 1-gene/species paths (P1, P2, P3).
///   - Stage 3 merges P1 + P2 into exact 7-gene OG-1 while keeping 4-gene OG-2 separate.
#[test]
fn test_four_species_2r_wgd_vs_preroot_end_to_end() {
    // Nodes:
    // OG-1a: 0=H1a, 1=M1a, 2=Z1a, 6=O1
    // OG-1b: 3=H1b, 4=M1b, 5=Z1b
    // OG-2 : 7=H2,  8=M2,  9=Z2, 10=O2
    let species = vec![0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3];
    let mut e = Vec::new();

    // OG-1a internal ortholog edges
    for &(u, v, w) in &[
        (0, 1, 1.02),
        (1, 2, 1.00),
        (0, 2, 0.98),
        (0, 6, 0.95),
        (1, 6, 0.94),
        (2, 6, 0.96),
    ] {
        e.push((u, v, w, w));
    }
    // OG-1b internal ortholog edges + balanced links to shared single-copy Fly O1
    for &(u, v, w) in &[
        (3, 4, 1.01),
        (4, 5, 0.99),
        (3, 5, 0.97),
        (3, 6, 0.92),
        (4, 6, 0.91),
        (5, 6, 0.93),
    ] {
        e.push((u, v, w, w));
    }
    // 2R WGD post-root cross-copy edges inside OG-1 (moderately strong)
    for &a in &[0u32, 1, 2] {
        for &b in &[3u32, 4, 5] {
            e.push((a, b, 0.78, 0.68));
        }
    }
    // OG-2 internal ortholog edges
    for &(u, v, w) in &[
        (7, 8, 1.03),
        (8, 9, 1.00),
        (7, 9, 0.99),
        (7, 10, 0.94),
        (8, 10, 0.93),
        (9, 10, 0.95),
    ] {
        e.push((u, v, w, w));
    }
    // Pre-root cross-OG noise edges between OG-1 and OG-2 (moderate raw weights!)
    for &a in &[0u32, 1, 2, 3, 4, 5, 6] {
        for &b in &[7u32, 8, 9, 10] {
            e.push((a, b, 0.50, 0.50));
        }
    }

    let comp = build_local_csr(species, e);
    let sp_dist = SpeciesDistanceMatrix {
        num_species: 4,
        dist: vec![
            0.0, 0.20, 0.65, 1.48, 0.20, 0.0, 0.65, 1.48, 0.65, 0.65, 0.0, 1.48, 1.48, 1.48, 1.48,
            0.0,
        ],
        rbh_medians: vec![1.0; 16],
    };
    let sp_names = vec![
        "Human".into(),
        "Mouse".into(),
        "Zebrafish".into(),
        "Fly".into(),
    ];

    // Stage 1c: OG mode (protects 2R WGD via Fly outgroup D_same=1.48 > Fish D_wit=0.65)
    let w_params = WitnessParams {
        strict_pairwise: false,
        ..WitnessParams::default()
    };
    let cleaned_w = reweight_edges(&comp, &sp_dist, &w_params);

    let ei_wgd = comp.find_edge(0, 4).unwrap(); // (H1a, M1b)
    let ei_pre = comp.find_edge(3, 8).unwrap(); // (H1b, M2)
    assert!(
        cleaned_w[ei_wgd] > 0.65,
        "2R WGD edge should survive intact, got {}",
        cleaned_w[ei_wgd]
    );
    assert!(
        cleaned_w[ei_pre] < 0.02,
        "Pre-root cross-OG edge should be crushed, got {}",
        cleaned_w[ei_pre]
    );

    // Stage 2: SeqGrow_MST extracts 3 clean species-disjoint paths
    let paths = extract_paths(
        &comp,
        &cleaned_w,
        &sp_dist,
        &sp_names,
        &PathParams::default(),
    );
    assert_eq!(paths.len(), 3, "Expected 3 clean paths, got {paths:?}");

    // Stage 3: Tributary reassembly merges OG-1a + OG-1b and keeps OG-2 separate
    let clusters = merge_tributaries(&comp, &cleaned_w, &paths, &sp_dist, &MergeParams::default());
    assert_eq!(clusters.len(), 2, "Expected 2 exact OGs, got {clusters:?}");
    let mut sets: Vec<Vec<u32>> = clusters.into_iter().map(|c| c.members).collect();
    sets.sort_by_key(|s| s[0]);
    assert_eq!(sets[0], vec![0, 1, 2, 3, 4, 5, 6]);
    assert_eq!(sets[1], vec![7, 8, 9, 10]);

    // Verify strict_pairwise mode suppresses 2R WGD edge as well
    let pw_params = WitnessParams {
        strict_pairwise: true,
        ..WitnessParams::default()
    };
    let cleaned_pw = reweight_edges(&comp, &sp_dist, &pw_params);
    assert!(
        cleaned_pw[ei_wgd] < 0.25,
        "In strict-pairwise mode 2R WGD cross-copy edge should be suppressed, got {}",
        cleaned_pw[ei_wgd]
    );
}

/// Test 3: Chimera dual-coverage suppression using real `parasail-rs` two-pass alignment.
///
/// Protein A (300 aa = Domain X 100aa + Domain Y 200aa) vs:
/// - Protein A' (300 aa full-length homolog of X+Y with ~80% identity)
/// - Protein B  (100 aa single-domain protein identical to Domain X)
///
/// Verifies that `align_pairs_parasail` + Stage 1 normalization gives A-A' a much higher
/// score than the partial-domain chimera bridge A-B.
#[test]
fn test_parasail_chimera_dual_coverage_suppression() {
    let dom_x = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALR";
    let dom_y = b"PDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTM";
    let mut seq_a = Vec::new();
    seq_a.extend_from_slice(dom_x);
    seq_a.extend_from_slice(dom_y);

    // Full-length diverged ortholog A' (~80% identical across both domains)
    let mut seq_a_orth = seq_a.clone();
    for i in (4..seq_a_orth.len()).step_by(5) {
        seq_a_orth[i] = if seq_a_orth[i] == b'A' { b'S' } else { b'A' };
    }
    // Single-domain protein B (100% identical to dom_x only)
    let seq_b = dom_x.to_vec();

    let mut seq_buf = Vec::new();
    let mut offsets = vec![0usize];
    for s in [&seq_a, &seq_a_orth, &seq_b] {
        seq_buf.extend_from_slice(s);
        offsets.push(seq_buf.len());
    }
    let proteomes = ProteomeSet {
        species_names: vec!["SpA".into(), "SpB".into()],
        protein_names: vec!["A".into(), "A_orth".into(), "B_single".into()],
        protein_species: vec![0, 1, 1],
        seq_buf,
        seq_offsets: offsets,
    };

    let edges = align_pairs_parasail(&proteomes, &[(0, 1), (0, 2)], &AlignParams::default());
    assert_eq!(edges.len(), 2, "Both pairs should align with parasail");

    let e_orth = edges.iter().find(|e| e.v == 1).unwrap();
    let e_chim = edges.iter().find(|e| e.v == 2).unwrap();

    // Dual coverage check: A-B covers ~100% of B but only ~33% of A!
    assert!(e_chim.cov_v > 0.90 && e_chim.cov_u < 0.40);
    assert!(e_orth.cov_u > 0.90 && e_orth.cov_v > 0.90);

    // Stage 1 normalized raw_score must rank full-length A-A' far above chimera bridge A-B.
    let (_dist, comps) = build_components(&proteomes, &edges, &NormParams::default());
    assert_eq!(comps.len(), 1);
    let c = &comps[0];
    let ei_o = c.find_edge(0, 1).unwrap();
    let ei_c = c.find_edge(0, 2).unwrap();
    assert!(
        c.edges[ei_o].raw_score > 1.8 * c.edges[ei_c].raw_score,
        "Full-length ortholog raw_score ({}) must greatly exceed chimera bridge ({})",
        c.edges[ei_o].raw_score,
        c.edges[ei_c].raw_score
    );
}

/// Test 4: Giant superfamily stress test (40 species x 100 paralog subfamilies = 4,000 proteins
/// in ONE connected component with sparse cross-subfamily noise edges).
/// Verifies that sparse bipartite block decomposition (`paths.rs`) and sparse heap merging
/// (`reassemble.rs`) recover all 100 backbone paths accurately in well under a second.
#[test]
fn test_giant_superfamily_sparse_solver() {
    let n_sp = 40usize;
    let n_sub = 100usize;
    let cn = n_sp * n_sub;

    let mut species = Vec::with_capacity(cn);
    for sub in 0..n_sub {
        for s in 0..n_sp {
            let _ = sub;
            species.push(s as SpeciesId);
        }
    }

    // Build strong intra-subfamily ortholog rings/chains + sparse weak cross-subfamily bridges
    // so all 4,000 nodes form a single giant connected component.
    let mut edges_raw = Vec::new();
    for sub in 0..n_sub {
        let base = (sub * n_sp) as u32;
        for s in 0..n_sp {
            let u = base + s as u32;
            // Connect each gene to its next 3 species neighbors inside the same subfamily.
            for step in 1..=3 {
                let v = base + ((s + step) % n_sp) as u32;
                edges_raw.push((u, v, 0.90, 0.90));
            }
        }
        // Weak cross-subfamily bridge (below tau=0.25 after witness) linking all 100 subfamilies.
        if sub + 1 < n_sub {
            let u = base;
            let v = ((sub + 1) * n_sp + 1) as u32;
            edges_raw.push((u, v, 0.16, 0.16));
        }
    }

    let comp = build_local_csr(species, edges_raw);
    let cleaned_w: Vec<f32> = comp.edges.iter().map(|e| e.norm_weight).collect();
    let dist = vec![0.3f32; n_sp * n_sp];
    let sp_dist = SpeciesDistanceMatrix {
        num_species: n_sp,
        dist,
        rbh_medians: vec![1.0; n_sp * n_sp],
    };
    let sp_names: Vec<String> = (0..n_sp).map(|s| format!("Sp{s:02}")).collect();

    let t0 = std::time::Instant::now();
    let paths = extract_paths(
        &comp,
        &cleaned_w,
        &sp_dist,
        &sp_names,
        &PathParams::default(),
    );
    let t_paths = t0.elapsed();

    let t1 = std::time::Instant::now();
    let clusters = merge_tributaries(&comp, &cleaned_w, &paths, &sp_dist, &MergeParams::default());
    let t_merge = t1.elapsed();

    eprintln!(
        "Giant superfamily (4000 nodes, {} edges): paths={} ({:.3}s), clusters={} ({:.3}s)",
        comp.num_edges(),
        paths.len(),
        t_paths.as_secs_f64(),
        clusters.len(),
        t_merge.as_secs_f64()
    );
    assert_eq!(
        paths.len(),
        n_sub,
        "Must recover all 100 paralogous backbone paths"
    );
    assert!(
        paths.iter().all(|p| p.len() == n_sp),
        "Every backbone path must contain all 40 species"
    );
    assert_eq!(
        clusters.len(),
        n_sub,
        "Weak bridges must not over-merge subfamilies"
    );
}

/// Test 5: Pre-root root-spanning paralogs stay separated under Stage 3 duplication-depth scaling
/// even when cross-paralog edges survive moderately, while path-OG membership remains 100% consistent.
#[test]
fn test_duplication_depth_separates_root_spanning_paralogs() {
    // Two root-spanning paralog paths across 4 species (0=Human, 1=Mouse, 2=Zebrafish, 3=Fly):
    // Path 0: {0, 1, 2, 3}, Path 1: {4, 5, 6, 7}, both spanning full root distance d=1.50.
    // Moderate cross-paralog edges (cleaned_w = 0.28 -> q = 0.28 < theta_0^(1/2) = 0.374)
    // would merge under a flat threshold, but must remain split at full root overlap (rho = 1).
    let species = vec![0, 1, 2, 3, 0, 1, 2, 3];
    let mut e = Vec::new();
    for base in [0u32, 4u32] {
        for i in 0..4u32 {
            for j in (i + 1)..4u32 {
                e.push((base + i, base + j, 1.0, 1.0));
            }
        }
    }
    for i in 0..4u32 {
        for j in 0..4u32 {
            e.push((i, 4 + j, 0.50, 0.50));
        }
    }
    let comp = build_local_csr(species, e);
    let cleaned_w: Vec<f32> = comp
        .edges
        .iter()
        .map(|edge| {
            if (edge.u < 4) == (edge.v < 4) {
                1.0
            } else {
                0.28
            }
        })
        .collect();
    let sp_dist = SpeciesDistanceMatrix {
        num_species: 4,
        dist: vec![
            0.0, 0.20, 0.65, 1.50, 0.20, 0.0, 0.65, 1.50, 0.65, 0.65, 0.0, 1.50, 1.50, 1.50, 1.50,
            0.0,
        ],
        rbh_medians: vec![1.0; 16],
    };
    let paths = vec![vec![0, 1, 2, 3], vec![4, 5, 6, 7]];
    let clusters = merge_tributaries(&comp, &cleaned_w, &paths, &sp_dist, &MergeParams::default());
    assert_eq!(
        clusters.len(),
        2,
        "Root-spanning pre-root paralogs must remain separated"
    );
    assert_eq!(clusters[0].local_path_indices.len(), 1);
    assert_eq!(clusters[1].local_path_indices.len(), 1);
}

#[test]
fn tied_merges_discard_stale_scores_after_cluster_growth() {
    // Both bridges initially have q = 1.0. After merging paths 0 and 1,
    // the remaining bridge drops to q = 1 / sqrt(2) ~= 0.707, below sqrt(0.6) ~= 0.775.
    let comp = build_local_csr(
        vec![0, 1, 0, 1, 0, 1],
        vec![(0, 2, 1.0, 1.0), (0, 4, 1.0, 1.0)],
    );
    let distances = SpeciesDistanceMatrix {
        num_species: 2,
        dist: vec![0.0, 1.0, 1.0, 0.0],
        rbh_medians: vec![1.0; 4],
    };
    let paths = [vec![0, 1], vec![2, 3], vec![4, 5]];
    let params = MergeParams {
        min_ratio: 0.6,
        ..MergeParams::default()
    };
    let groups = merge_tributaries(&comp, &[1.0; 2], &paths, &distances, &params);
    assert_eq!(groups.len(), 2);
    assert_eq!(groups[0].members, [0, 1, 2, 3]);
    assert_eq!(groups[0].local_path_indices, [0, 1]);
    assert_eq!(groups[1].local_path_indices, [2]);
}

#[test]
fn merged_cluster_inherits_neighbors_and_preserves_path_ids() {
    // Path 1 absorbs path 2. Their merged cluster must inherit the edge from 2 to 0.
    let comp = build_local_csr(
        vec![0, 1, 0, 1, 0, 1, 1],
        vec![(0, 4, 0.8, 0.8), (2, 4, 1.0, 1.0), (0, 6, 0.6, 0.6)],
    );
    let weights: Vec<_> = comp.edges.iter().map(|e| e.norm_weight).collect();
    let distances = SpeciesDistanceMatrix {
        num_species: 2,
        dist: vec![0.0, 1.0, 1.0, 0.0],
        rbh_medians: vec![1.0; 4],
    };
    let paths = [vec![0, 1], vec![2, 3], vec![4, 5]];
    let groups = merge_tributaries(&comp, &weights, &paths, &distances, &MergeParams::default());
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].members, [0, 1, 2, 3, 4, 5, 6]);
    assert_eq!(groups[0].local_path_indices, [0, 1, 2]);
}

#[test]
fn singleton_batch_attachment_is_order_independent() {
    // Unassigned node 2 links to path 0 (w=0.6) and to unassigned node 3 (w=1.0), while
    // node 3 has no direct edge to path 0. Batch attachment must ignore vertex ordering and
    // never let newly attached node 2 chain-pull node 3 into path 0.
    let distances = SpeciesDistanceMatrix {
        num_species: 2,
        dist: vec![0.0, 1.0, 1.0, 0.0],
        rbh_medians: vec![1.0; 4],
    };
    let forward = build_local_csr(
        vec![0, 1, 0, 1],
        vec![(0, 1, 1.0, 1.0), (0, 2, 0.6, 0.6), (2, 3, 1.0, 1.0)],
    );
    let fw: Vec<_> = forward.edges.iter().map(|e| e.norm_weight).collect();
    let g_fwd = merge_tributaries(
        &forward,
        &fw,
        &[vec![0, 1]],
        &distances,
        &MergeParams::default(),
    );
    assert_eq!(g_fwd.len(), 1);
    assert_eq!(g_fwd[0].members, [0, 1, 2]);

    // Swap IDs of the two singletons (2 <-> 3) and confirm the exact same set attaches.
    let swapped = build_local_csr(
        vec![0, 1, 1, 0],
        vec![(0, 1, 1.0, 1.0), (0, 3, 0.6, 0.6), (2, 3, 1.0, 1.0)],
    );
    let sw: Vec<_> = swapped.edges.iter().map(|e| e.norm_weight).collect();
    let g_swp = merge_tributaries(
        &swapped,
        &sw,
        &[vec![0, 1]],
        &distances,
        &MergeParams::default(),
    );
    assert_eq!(g_swp.len(), 1);
    assert_eq!(g_swp[0].members, [0, 1, 3]);
}

#[test]
fn reciprocal_hits_include_ties_without_paths_and_never_duplicate_path_pairs() {
    let g = build_local_csr(
        vec![2, 9, 9, 9],
        vec![
            (0, 1, 0.8, 0.5),
            (0, 2, 0.8, 0.4),
            (0, 3, 0.6, 1.0),
            (1, 2, 1.0, 1.0),
        ],
    );
    let weights = [0.0; 4];
    for paths in [vec![], vec![vec![0, 1]]] {
        let mut pairs: Vec<_> = extract_ortholog_pairs(&g, &weights, &paths)
            .into_iter()
            .map(|p| (p.u, p.v))
            .collect();
        pairs.sort_unstable();
        assert_eq!(pairs, [(0, 1), (0, 2)]);
    }
}

#[test]
fn copy_must_match_both_the_pivot_and_its_best_alternative() {
    for (score, expected) in [(0.7, false), (0.8, true)] {
        let g = build_local_csr(
            vec![0, 0, 1, 1],
            vec![(0, 1, score, 1.0), (1, 2, 0.6, 1.0), (0, 3, 0.8, 1.0)],
        );
        let pairs = extract_ortholog_pairs(&g, &[1.0; 3], &[vec![1, 2]]);
        assert_eq!(pairs.iter().any(|p| (p.u, p.v) == (0, 2)), expected);
    }
}

#[test]
fn path_competition_penalizes_a_weaker_raw_match() {
    let g = build_local_csr(vec![0, 1, 1], vec![(0, 1, 0.3, 0.9), (0, 2, 0.9, 0.8)]);
    let dist = SpeciesDistanceMatrix {
        num_species: 2,
        dist: vec![0.0, 0.5, 0.5, 0.0],
        rbh_medians: vec![1.0; 4],
    };
    let paths = extract_paths(
        &g,
        &[0.9, 0.8],
        &dist,
        &["A".into(), "B".into()],
        &PathParams::default(),
    );
    assert_eq!(paths, [vec![0, 2]]);
}
