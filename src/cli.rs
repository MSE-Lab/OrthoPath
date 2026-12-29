use std::path::PathBuf;

use clap::builder::Styles;
use clap::builder::styling::{Ansi256Color, AnsiColor, Effects, Style};
use clap::{Parser, ValueEnum};

use crate::algo::{paths::PathParams, reassemble::MergeParams, witness::WitnessParams};
use crate::graph::{
    align::AlignParams,
    kmer::{KmerParams, SeedMode},
    normalize::NormParams,
};

fn cli_styles() -> Styles {
    let cyan = Style::new().fg_color(Some(Ansi256Color(31).into()));
    let heading = cyan.effects(Effects::BOLD);
    Styles::styled()
        .header(heading)
        .usage(heading)
        .literal(cyan)
        .placeholder(Style::new().effects(Effects::DIMMED))
        .error(
            Style::new()
                .fg_color(Some(AnsiColor::Red.into()))
                .effects(Effects::BOLD),
        )
        .valid(Style::new().fg_color(Some(AnsiColor::Green.into())))
        .invalid(Style::new().fg_color(Some(AnsiColor::Yellow.into())))
}

const EXAMPLES: &str = "\
Examples:
  orthopath -i proteomes/ -o results/ -t 16
  orthopath -i proteomes/ -o results/ --fast
  orthopath -i proteomes/ -o results/ --save-edges --write-fasta
  orthopath -i proteomes/ --edges results/edges.bin -o rerun/";

fn nonnegative(s: &str) -> Result<f32, String> {
    s.parse::<f32>()
        .ok()
        .filter(|x| x.is_finite() && *x >= 0.0)
        .ok_or_else(|| "expected a nonnegative finite number".into())
}

fn fraction(s: &str) -> Result<f32, String> {
    s.parse::<f32>()
        .ok()
        .filter(|x| (0.0..=1.0).contains(x))
        .ok_or_else(|| "expected a fraction in [0, 1]".into())
}

fn positive<T: std::str::FromStr + Copy + Into<f64>>(s: &str) -> Result<T, String> {
    s.parse::<T>()
        .ok()
        .filter(|&x| x.into().is_finite() && x.into() > 0.0)
        .ok_or_else(|| "expected a positive finite number".into())
}

fn parse_min_jaccard(s: &str) -> Result<f32, String> {
    fraction(s)
        .ok()
        .filter(|&x| x > 0.0)
        .ok_or_else(|| "Jaccard threshold must be in (0, 1]".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ColorChoice {
    /// Enable color on interactive terminals (respects NO_COLOR).
    Auto,
    /// Always emit ANSI color codes.
    Always,
    /// Disable ANSI color codes.
    Never,
}

/// Infer orthogroups and ortholog paths from protein FASTA.
#[derive(Debug, Clone, Parser)]
#[command(
    name = "orthopath",
    version,
    long_about = None,
    help_template = "{before-help}OrthoPath v{version}  ·  {about}\n\n{usage-heading} {usage}\n\n{all-args}{after-help}",
    styles = cli_styles(),
    after_help = "Example: orthopath -i proteomes/ -o results/ -t 16",
    after_long_help = EXAMPLES
)]
pub struct Cli {
    /// Proteome directory or FASTA files
    ///
    /// Use one file per species or a merged FASTA with species prefixes.
    /// Supports .gz, .bz2, .xz and .zst compression.
    #[arg(short, long = "input", required = true, num_args = 1.., value_name = "INPUT")]
    pub inputs: Vec<PathBuf>,

    /// Output directory (created if missing)
    #[arg(short, long, value_name = "DIR")]
    pub output: PathBuf,

    /// Species delimiter for merged FASTA headers, e.g. "Species|Gene"
    #[arg(long, default_value = "|", value_name = "STR", hide_short_help = true)]
    pub sep: String,

    /// Worker threads (0 = all cores)
    #[arg(short, long, default_value_t = 0, value_name = "N")]
    pub threads: usize,

    /// Use longer seeds and skip alignment rescue
    ///
    /// The Murphy-12 spaced seed has weight 7 and spans 9 residues.
    #[arg(long)]
    pub fast: bool,

    /// Lower the Jaccard cutoff to 0.008 (0.0025 with -k)
    #[arg(long, conflicts_with_all = ["fast", "edges", "no_refine"])]
    pub sensitive: bool,

    /// Reuse edges.bin or import BLAST6 TSV
    #[arg(long, value_name = "FILE")]
    pub edges: Option<PathBuf>,

    /// Strict pairwise orthology mode: disable post-root outgroup protection and emit ortholog_pairs.tsv
    #[arg(long, hide_short_help = true)]
    pub strict_pairwise: bool,

    /// Export unaligned .faa sequence files per ortholog path for phylogenomics
    #[arg(long, hide_short_help = true, help_heading = "Extra Outputs")]
    pub write_fasta: bool,

    /// Emit pairwise ortholog table ortholog_pairs.tsv
    #[arg(long, hide_short_help = true, help_heading = "Extra Outputs")]
    pub emit_pairs: bool,

    /// Save aligned graph edges as zero-copy binary edges.bin in the output directory
    #[arg(long, hide_short_help = true, help_heading = "Extra Outputs")]
    pub save_edges: bool,

    /// Emit structured JSON files (ogs.json and run_stats.json)
    #[arg(long, hide_short_help = true, help_heading = "Extra Outputs")]
    pub json: bool,

    /// Override default Murphy-12 spaced seed with exact 20-letter k-mer length (5 or 6)
    #[arg(short, long, value_parser = clap::value_parser!(u8).range(5..=6), value_name = "5|6")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub kmer: Option<u8>,

    /// Custom seed Jaccard candidate cutoff in (0, 1] (overrides preset default)
    #[arg(
        long,
        value_parser = parse_min_jaccard,
        value_name = "FLOAT",
        conflicts_with_all = ["edges", "sensitive"],
        hide_short_help = true,
        help_heading = "Advanced"
    )]
    pub min_jaccard: Option<f32>,

    /// Maximum number of proteins containing a seed before it is masked (at least 2)
    #[arg(long, default_value_t = KmerParams::default().max_postings as u32, value_parser = clap::value_parser!(u32).range(2..), conflicts_with = "edges")]
    #[arg(hide_short_help = true, help_heading = "Advanced", value_name = "N")]
    pub max_postings: u32,

    /// Maximum intrinsic pairwise E-value for SW and imported hits (positive)
    #[arg(long, default_value_t = AlignParams::default().max_pair_evalue, value_parser = positive::<f64>, conflicts_with = "no_refine")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub max_pair_evalue: f64,

    /// Minimum coverage on at least one protein in the pair [0, 1]
    #[arg(long, alias = "min-max-cov", default_value_t = AlignParams::default().min_max_cov, value_parser = fraction, conflicts_with = "no_refine")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub min_coverage: f32,

    /// Minimum normalized edge weight after rescue (zero disables the cutoff)
    #[arg(long, default_value_t = NormParams::default().min_norm_weight, value_parser = nonnegative)]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub min_norm_weight: f32,

    /// Disable built-in Smith-Waterman refinement and use pure k-mer Jaccard weights
    #[arg(long, hide_short_help = true, help_heading = "Advanced")]
    pub no_refine: bool,

    /// Accelerate Smith-Waterman refinement on GPU via CUDA or wgpu (auto-falls back to CPU if unavailable)
    #[cfg(feature = "gpu")]
    #[arg(long, conflicts_with_all = ["edges", "no_refine"])]
    pub gpu: bool,

    /// Max component size for full all-pairs intra-component SW rescue (larger components use 2-hop rescue; 0 disables)
    #[arg(long, default_value_t = 300, value_name = "N")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub rescue_max: usize,

    /// Strongest neighbors per hub in large-component two-hop rescue (at least 2)
    #[arg(long, default_value_t = AlignParams::default().two_hop_top_k as u32, value_parser = clap::value_parser!(u32).range(2..), conflicts_with_all = ["edges","fast","no_refine"])]
    #[arg(hide_short_help = true, help_heading = "Advanced", value_name = "N")]
    pub two_hop_top_k: u32,

    /// Four-point witness relative margin tolerance (delta)
    #[arg(long, default_value_t = 0.08, value_name = "FLOAT")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub delta: f32,

    /// Pre-root witness effective-clade exponential decay rate (lambda)
    #[arg(long, default_value_t = 3.0, value_name = "FLOAT")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub lambda: f32,

    /// Single-copy outgroup symmetry and reverse-dominance threshold [0, 1]
    #[arg(long, default_value_t = WitnessParams::default().alpha, value_parser = fraction, conflicts_with = "strict_pairwise")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub alpha: f32,

    /// Relative depth for shallow witnesses and peer outgroups [0, 1]
    #[arg(long, default_value_t = WitnessParams::default().root_floor, value_parser = fraction, conflicts_with = "strict_pairwise")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub root_floor: f32,

    /// Multiplier on lambda for shallow witnesses [0, 1]
    #[arg(long, default_value_t = WitnessParams::default().shallow_scale, value_parser = fraction, conflicts_with = "strict_pairwise")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub shallow_scale: f32,

    /// Stage 2 path edge net-reward threshold (tau)
    #[arg(long, default_value_t = 0.25, value_name = "FLOAT")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub tau: f32,

    /// Maximum path refinement sweeps (0 skips refinement)
    #[arg(long, default_value_t = PathParams::default().max_sweeps, value_name = "N")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub max_sweeps: usize,

    /// Stage 3 base relative cohesion merge threshold (theta_0)
    #[arg(long, default_value_t = 0.14, value_name = "FLOAT")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub min_ratio: f32,

    /// Positive depth exponent for orthogroup merging
    #[arg(long, default_value_t = MergeParams::default().depth_pow, value_parser = positive::<f32>, conflicts_with = "strict_pairwise")]
    #[arg(
        hide_short_help = true,
        help_heading = "Advanced",
        value_name = "FLOAT"
    )]
    pub depth_pow: f32,

    /// Suppress progress, warnings and summary
    #[arg(short, long)]
    pub quiet: bool,

    /// Show diagnostics, files and per-species counts
    #[arg(short, long)]
    pub verbose: bool,

    /// Control colored terminal output
    #[arg(long, value_enum, default_value_t = ColorChoice::Auto, value_name = "WHEN")]
    #[arg(hide_short_help = true, help_heading = "Advanced")]
    pub color: ColorChoice,
}

impl Cli {
    pub fn effective_seed_mode(&self) -> SeedMode {
        if let Some(k) = self.kmer {
            SeedMode::Exact { k }
        } else if self.fast {
            SeedMode::SpacedMurphy12Fast
        } else {
            SeedMode::SpacedMurphy12
        }
    }

    pub fn effective_min_jaccard(&self) -> f32 {
        if let Some(j) = self.min_jaccard {
            return j;
        }
        match (self.effective_seed_mode(), self.sensitive) {
            (SeedMode::Exact { .. }, true) => 0.0025,
            (SeedMode::Exact { .. }, false) => 0.01,
            (SeedMode::SpacedMurphy12Fast, _) => 0.015,
            (SeedMode::SpacedMurphy12, true) => 0.008,
            (SeedMode::SpacedMurphy12, false) => {
                crate::graph::kmer::KmerParams::default().min_jaccard
            }
        }
    }

    pub(crate) fn wants_pairs(&self) -> bool {
        self.emit_pairs || self.strict_pairwise
    }

    pub fn effective_rescue_max(&self) -> usize {
        if self.fast || self.no_refine {
            0
        } else {
            self.rescue_max
        }
    }
}
