//! OrthoPath infers ortholog paths and orthogroups from protein FASTA files.
//! See [run_pipeline] for the four stages of a complete run.

pub mod algo;
pub mod cli;
pub mod graph;
pub mod io;
pub mod stats;
pub mod types;
pub mod ui;

use std::time::Instant;

use anyhow::Result;

use crate::cli::Cli;
use crate::graph::Graph;
use crate::graph::align::{
    AlignParams, candidates_to_kmer_edges, refine_and_rescue_csr_with_progress,
};
use crate::graph::kmer::{KmerParams, find_candidates, find_candidates_csr};
use crate::graph::normalize::{
    NormParams, build_components_from_raw, compute_self_medians, extract_raw_edges,
};
use crate::io::edges::{EdgeStorage, load_external_edges, open_edges, write_binary_edges};
use crate::io::fasta::{detect_nucleotide_like_species, load_proteomes};
use crate::io::writer::{OutputOptions, write_results, write_run_stats_json};
use crate::stats::{RunStats, peak_rss_mb};
use crate::types::{InferenceResult, ProteomeSet};
use crate::ui::{Ui, fmt_count, quantity};

/// Load proteomes, build the similarity graph, solve paths and write the results.
pub fn run_pipeline(cli: &Cli) -> Result<(InferenceResult, RunStats)> {
    let start = Instant::now();
    let ui = Ui::from_cli(cli);
    ui.print_header(cli, rayon::current_num_threads());

    let (mut proteomes, load_secs) = load_inputs(cli, &ui)?;
    let (graph, graph_secs) = build_graph(cli, &ui, &mut proteomes)?;

    let solve_start = Instant::now();
    let solve_work: u64 = graph.components.iter().map(algo::component_work).sum();
    let progress = ui.progress(3, "Solve paths", "components", Some(solve_work));
    let result = algo::solve(cli, &proteomes, graph, &progress);
    progress.finish_and_clear();
    let solve_secs = solve_start.elapsed().as_secs_f64();
    ui.step_done(
        3,
        "Solve paths",
        &[
            quantity(result.paths.len(), "path"),
            quantity(result.orthogroups.len(), "orthogroup"),
        ],
        None,
        solve_secs,
    );

    let write_start = Instant::now();
    let write_spinner = ui.progress(4, "Write outputs", "writing files...", None);
    let options = OutputOptions {
        write_fasta: cli.write_fasta,
        emit_pairs: cli.wants_pairs(),
        emit_json: cli.json,
    };
    let mut files = write_results(&cli.output, &proteomes, &result, options, cli.save_edges)?;
    let stats = RunStats {
        num_species: proteomes.num_species(),
        num_proteins: proteomes.num_proteins(),
        num_aligned_edges: result.num_aligned_edges,
        num_components: result.num_components,
        num_paths: result.paths.len(),
        num_orthogroups: result.orthogroups.len(),
        num_pairs: result.pairs.len(),
        load_secs,
        graph_secs,
        solve_secs,
        write_secs: write_start.elapsed().as_secs_f64(),
        total_secs: start.elapsed().as_secs_f64(),
        peak_rss_mb: peak_rss_mb(),
    };
    if cli.json {
        write_run_stats_json(&cli.output, &stats)?;
        files.push("run_stats.json".into());
    }
    write_spinner.finish_and_clear();
    let written = if cli.write_fasta {
        format!("{} + path_seqs/", quantity(files.len() - 1, "file"))
    } else {
        quantity(files.len(), "file")
    };
    ui.step_done(4, "Write outputs", &[written], None, stats.write_secs);
    ui.print_summary(&proteomes, &result, &stats, &cli.output, &files);
    Ok((result, stats))
}

fn load_inputs(cli: &Cli, ui: &Ui) -> Result<(ProteomeSet, f64)> {
    let start = Instant::now();
    let spinner = ui.progress(1, "Load proteomes", "reading FASTA files...", None);
    let proteomes = load_proteomes(&cli.inputs, &cli.sep)?;
    spinner.finish_and_clear();
    let elapsed = start.elapsed().as_secs_f64();
    ui.step_done(
        1,
        "Load proteomes",
        &[
            format!("{} species", fmt_count(proteomes.num_species())),
            quantity(proteomes.num_proteins(), "protein"),
        ],
        None,
        elapsed,
    );
    for (species, fraction) in detect_nucleotide_like_species(&proteomes) {
        ui.print_warning(
            &format!(
                "species '{species}' looks like nucleotide sequence ({:.1}% ACGTN)",
                fraction * 100.0
            ),
            Some("OrthoPath expects protein FASTA (.faa); translate CDS first"),
        );
    }
    Ok((proteomes, elapsed))
}

fn build_graph(cli: &Cli, ui: &Ui, proteomes: &mut ProteomeSet) -> Result<(Graph, f64)> {
    let start = Instant::now();
    let (storage, note) = similarity_edges(cli, ui, proteomes)?;
    let edges = storage.as_slice();
    let num_edges = edges.len();
    if cli.save_edges {
        let spinner = ui.progress(2, "Build graph", "saving edges...", None);
        std::fs::create_dir_all(&cli.output)?;
        write_binary_edges(&cli.output.join("edges.bin"), edges)?;
        spinner.finish_and_clear();
    }

    let spinner = ui.progress(2, "Build graph", "normalizing weights...", None);
    let params = NormParams {
        is_kmer_only: cli.no_refine && cli.edges.is_none(),
        max_pair_evalue: cli.max_pair_evalue,
        min_max_cov: cli.min_coverage,
        min_norm_weight: cli.min_norm_weight,
    };
    let medians = if params.is_kmer_only {
        Vec::new()
    } else {
        compute_self_medians(proteomes)
    };
    if !cli.write_fasta {
        proteomes.release_residues();
    }
    let raw = extract_raw_edges(proteomes, edges, &params);
    drop(storage);
    if !cli.write_fasta {
        proteomes.release_sequences();
    }
    let (distances, components) = build_components_from_raw(proteomes, raw, &medians, &params);
    spinner.finish_and_clear();
    let elapsed = start.elapsed().as_secs_f64();
    ui.step_done(
        2,
        "Build graph",
        &[
            quantity(num_edges, "edge"),
            quantity(components.len(), "component"),
        ],
        note.as_deref(),
        elapsed,
    );
    Ok((
        Graph {
            components,
            distances,
            num_edges,
        },
        elapsed,
    ))
}

fn similarity_edges(
    cli: &Cli,
    ui: &Ui,
    proteomes: &ProteomeSet,
) -> Result<(EdgeStorage, Option<String>)> {
    if let Some(path) = &cli.edges {
        let spinner = ui.progress(2, "Build graph", "loading external edges...", None);
        // Saving may truncate the input cache itself. Release its mapping first.
        let storage = if cli.save_edges {
            EdgeStorage::Owned(load_external_edges(path, proteomes, 1e-3)?)
        } else {
            open_edges(path, proteomes, 1e-3)?
        };
        spinner.finish_and_clear();
        return Ok((storage, None));
    }

    let seeds = KmerParams {
        mode: cli.effective_seed_mode(),
        min_jaccard: cli.effective_min_jaccard(),
        max_postings: cli.max_postings as usize,
    };
    let spinner = ui.progress(2, "Build graph", "indexing seeds...", None);
    let (edges, count, method) = if cli.no_refine {
        let candidates = find_candidates(proteomes, &seeds);
        spinner.finish_and_clear();
        (
            candidates_to_kmer_edges(&candidates),
            candidates.len(),
            "k-mer weights only",
        )
    } else {
        let candidates = find_candidates_csr(proteomes, &seeds);
        spinner.finish_and_clear();
        let count = candidates.len();
        let params = AlignParams {
            max_pair_evalue: cli.max_pair_evalue,
            min_max_cov: cli.min_coverage,
            rescue_max: cli.effective_rescue_max(),
            two_hop_top_k: cli.two_hop_top_k as usize,
            #[cfg(feature = "gpu")]
            use_gpu: cli.gpu,
            ..AlignParams::default()
        };
        let method = if params.rescue_max == 0 {
            "SW refine"
        } else {
            "SW refine + rescue"
        };
        let edges = refine_and_rescue_csr_with_progress(proteomes, candidates, &params, Some(ui));
        (edges, count, method)
    };
    let note = cli.verbose.then(|| {
        format!(
            "{} candidate pairs: {count} (J >= {}) -> {method}",
            seeds.mode.label(),
            seeds.min_jaccard,
        )
    });
    Ok((EdgeStorage::Owned(edges), note))
}
