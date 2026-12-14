use std::fmt::Display;
use std::io::IsTerminal;
use std::path::Path;
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};
use std::time::Duration;

use console::{Term, measure_text_width, style, truncate_str};
use indicatif::{HumanCount, HumanDuration, ProgressBar, ProgressState, ProgressStyle};
use tabled::builder::Builder;
use tabled::settings::object::Columns;
use tabled::settings::{Alignment, Modify, Style};

use crate::cli::{Cli, ColorChoice};
use crate::stats::RunStats;
use crate::types::{InferenceResult, ProteomeSet};

const SPINNER_FRAMES: &[&str] = &["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"];

pub fn interactive() -> bool {
    std::io::stderr().is_terminal() && !std::env::var("TERM").is_ok_and(|s| s == "dumb")
}

// Leave two cells at each edge, even when the terminal is resized mid-run.
fn width() -> usize {
    content_width(Term::stderr().size().1)
}

fn content_width(columns: u16) -> usize {
    usize::from(columns).saturating_sub(4).min(104)
}

fn spaced(left: &str, right: &str, width: usize) -> String {
    let gap = width.saturating_sub(measure_text_width(left) + measure_text_width(right));
    if gap < 2 {
        return truncate_str(left, width, "").into_owned();
    }
    format!("{left}{:gap$}{right}", "")
}

#[derive(Debug, Clone)]
pub struct Ui {
    pub is_tty: bool,
    pub use_color: bool,
    pub quiet: bool,
    pub verbose: bool,
}

impl Ui {
    pub fn from_cli(cli: &Cli) -> Self {
        let is_tty = interactive();
        let use_color = resolve_color(cli.color, is_tty);
        Self {
            is_tty,
            use_color,
            quiet: cli.quiet,
            verbose: cli.verbose,
        }
    }

    fn paint<D: Display>(&self, value: D) -> console::StyledObject<D> {
        style(value).force_styling(self.use_color)
    }

    fn accent(&self, value: impl Display) -> String {
        self.paint(value).color256(31).bold().to_string()
    }

    fn dim(&self, value: impl Display) -> String {
        self.paint(value).dim().to_string()
    }

    fn green(&self, value: impl Display) -> String {
        self.paint(value).color256(35).bold().to_string()
    }

    fn rule(&self) {
        if self.is_tty {
            eprintln!("  {}", self.paint("─".repeat(width())).color256(245));
        }
    }

    fn separator(&self) -> &'static str {
        if self.is_tty { " · " } else { ", " }
    }

    pub fn print_header(&self, cli: &Cli, threads: usize) {
        if self.quiet {
            return;
        }
        let mode = if cli.edges.is_some() {
            "edges"
        } else if cli.fast {
            "fast"
        } else if cli.sensitive {
            "sensitive"
        } else if cli.no_refine {
            "kmer-only"
        } else {
            "default"
        };
        let version = env!("CARGO_PKG_VERSION");
        let workers = quantity(threads, "thread");
        if self.is_tty {
            let brand = format!(
                "{}  {}  {}",
                self.accent("●─●─●"),
                self.paint("OrthoPath").bold(),
                self.dim(format!("v{version}"))
            );
            let info = format!("{}  ·  {workers}", self.accent(mode));
            eprintln!("\n  {}", spaced(&brand, &info, width()));
        } else {
            eprintln!("OrthoPath v{version}, {mode}, {workers}");
        }
        if self.verbose {
            for input in &cli.inputs {
                eprintln!("  Input    {}", input.display());
            }
            if let Some(path) = &cli.edges {
                eprintln!("  Edges    {}", path.display());
            }
        }
        self.rule();
    }

    pub fn print_detail(&self, label: &str, value: &str) {
        if self.quiet {
            return;
        }
        eprintln!("  {}  {}", self.dim(format!("{label:<7}")), self.dim(value));
    }

    pub fn print_warning(&self, msg: &str, hint: Option<&str>) {
        if self.quiet {
            return;
        }
        eprintln!("{} {msg}", self.paint("warning:").yellow().bold());
        if let Some(h) = hint {
            eprintln!("  {}", self.dim(format!("hint: {h}")));
        }
    }

    fn stage(&self, step: u8, title: &str, width: usize) -> String {
        let title = self.paint(format!("{title:<16}")).bold();
        if width < 64 {
            return title.to_string();
        }
        format!("{}  {title}", self.dim(format!("{step}/4")))
    }

    fn meter(&self, state: &ProgressState, detail: &str, width: usize) -> String {
        let fraction = state.fraction().clamp(0.0, 1.0);
        let incomplete = state.len().is_some_and(|len| state.pos() < len);
        let pct = if incomplete {
            ((100.0 * fraction).floor() as u32).min(99)
        } else {
            100
        };
        let percent = self.accent(format!("{pct:>3}%"));
        let eta = if state.pos() == 0 || state.elapsed().as_millis() < 500 {
            "—".into()
        } else {
            let left = state.eta();
            if left.as_secs() == 0 && incomplete {
                "<1s".into()
            } else {
                format!("{:#}", HumanDuration(left))
            }
        };
        let tail = format!("{percent}  {}", self.dim(format!("ETA {eta:>4}")));
        let label = if width >= 36 {
            format!("{detail:<10}  ")
        } else {
            String::new()
        };
        let cells =
            width.saturating_sub(measure_text_width(&label) + measure_text_width(&tail) + 2);
        if cells < 5 {
            return percent;
        }
        let max_halves = cells * 2;
        let halves = if incomplete {
            ((fraction * max_halves as f32).floor() as usize).min(max_halves - 1)
        } else {
            max_halves
        };
        let full = halves / 2;
        let half = halves % 2;
        let fill = if full == 0 && half == 0 {
            String::new()
        } else if half == 1 {
            self.accent(format!("{}╸", "━".repeat(full)))
        } else {
            self.accent("━".repeat(full))
        };
        let track = self.paint("─".repeat(cells - full - half)).color256(245);
        format!("{label}{fill}{track}  {tail}")
    }

    pub fn progress(&self, step: u8, title: &str, detail: &str, total: Option<u64>) -> ProgressBar {
        if self.quiet || !self.is_tty || total == Some(0) {
            return ProgressBar::hidden();
        }
        let spin_ui = self.clone();
        let ui = self.clone();
        let (title, detail) = (title.to_owned(), detail.to_owned());
        // Keep each buffered frame on one row even if a resize races the width check.
        // Restore wrapping immediately and park the cursor at the start of the row.
        let previous = Arc::new(AtomicUsize::new(0));
        let style = ProgressStyle::with_template("\x1b[?7l  {spin}  {line}{wide_msg}\x1b[?7h\r")
            .expect("valid progress template")
            .with_key(
                "spin",
                move |state: &ProgressState, out: &mut dyn std::fmt::Write| {
                    let idx = ((state.elapsed().as_millis() / 80) as usize) % SPINNER_FRAMES.len();
                    let _ = write!(out, "{}", spin_ui.accent(SPINNER_FRAMES[idx]));
                },
            )
            .with_key(
                "line",
                move |state: &ProgressState, out: &mut dyn std::fmt::Write| {
                    let width = width();
                    // A narrower terminal can reflow the previous frame onto extra rows.
                    if previous.swap(width, Ordering::Relaxed) > width {
                        let _ = out.write_str("\x1b[J");
                    }
                    let stage = ui.stage(step, &title, width);
                    let space = width.saturating_sub(measure_text_width(&stage) + 4);
                    let body = if total.is_some() {
                        ui.meter(state, &detail, space)
                    } else {
                        ui.dim(&detail)
                    };
                    let line = format!("{stage} {body}");
                    let _ = out.write_str(&truncate_str(&line, width.saturating_sub(3), ""));
                },
            );
        // Sample at 25 Hz (40 ms) under a 30 Hz (33 ms) draw budget so steady ticks are never dropped
        // while keeping the Braille spinner at a calm 12.5 Hz (80 ms/frame).
        let bar = ProgressBar::with_draw_target(
            total,
            indicatif::ProgressDrawTarget::term(Term::buffered_stderr(), 30),
        )
        .with_style(style);
        bar.enable_steady_tick(Duration::from_millis(40));
        bar
    }

    pub fn step_done(
        &self,
        step: u8,
        title: &str,
        fields: &[String],
        sub_note: Option<&str>,
        secs: f64,
    ) {
        if self.quiet {
            return;
        }
        let summary = fields.join(self.separator());
        let time = fmt_duration(secs);
        if self.is_tty {
            let width = width();
            let row = format!(
                "{}  {} {summary}",
                self.green("✓"),
                self.stage(step, title, width)
            );
            eprintln!("  {}", spaced(&row, &self.dim(time), width));
        } else {
            eprintln!("[{step}/4] {title}: {summary} ({time})");
        }
        if let Some(note) = sub_note {
            eprintln!("          {}", self.dim(note));
        }
    }

    pub fn print_summary(
        &self,
        proteomes: &ProteomeSet,
        result: &InferenceResult,
        stats: &RunStats,
        output_dir: &Path,
        output_files: &[String],
    ) {
        if self.quiet {
            return;
        }

        let n_sp = proteomes.num_species();
        let n_prot = proteomes.num_proteins();

        let mut assigned_mask = vec![false; n_prot];
        let mut core_ogs = 0usize;
        let mut single_copy_ogs = 0usize;
        let mut sp_counts = vec![0usize; n_sp];
        let mut og_counts = vec![0usize; n_sp];

        for og in &result.orthogroups {
            sp_counts.fill(0);
            for &pid in &og.members {
                assigned_mask[pid as usize] = true;
                let sp = proteomes.species_of(pid) as usize;
                if sp_counts[sp] == 0 {
                    og_counts[sp] += 1;
                }
                sp_counts[sp] += 1;
            }
            if !sp_counts.contains(&0) {
                core_ogs += 1;
                if sp_counts.iter().all(|&c| c == 1) {
                    single_copy_ogs += 1;
                }
            }
        }
        let assigned = assigned_mask.iter().filter(|&&a| a).count();
        let assign_pct = if n_prot > 0 {
            100.0 * assigned as f64 / n_prot as f64
        } else {
            0.0
        };

        let sep = self.separator();
        let total = fmt_count(stats.num_orthogroups);
        let core = fmt_count(core_ogs);
        let single = fmt_count(single_copy_ogs);
        let rate = format!("{assign_pct:.1}%");
        let counts = format!("{} / {} proteins", fmt_count(assigned), fmt_count(n_prot));
        self.rule();
        let field = |label: &str, value: String| {
            eprintln!("  {}  {value}", self.paint(format!("{label:<12}")).bold());
        };
        eprintln!();
        field(
            "Orthogroups",
            format!(
                "{}{sep}{core} core{sep}{single} single-copy",
                self.accent(format!("{total:>6}"))
            ),
        );
        field(
            "Assigned",
            format!("{}{sep}{counts}", self.green(format!("{rate:>6}"))),
        );
        if self.verbose {
            self.print_species_table(proteomes, &og_counts, &assigned_mask);
            eprintln!("\n  {}", self.paint("Outputs").bold());
            for file in output_files {
                eprintln!("    {}", output_dir.join(file).display());
            }
        } else {
            field(
                "Output",
                self.accent(output_dir.join("orthogroups.tsv").display()),
            );
        }
        let time = fmt_duration(stats.total_secs);
        let peak = fmt_mem(stats.peak_rss_mb);
        eprintln!(
            "\n  {}",
            self.dim(format!("Completed in {time}{sep}{peak} peak RSS"))
        );
    }

    fn print_species_table(
        &self,
        proteomes: &ProteomeSet,
        og_counts: &[usize],
        assigned_mask: &[bool],
    ) {
        let n_sp = proteomes.num_species();
        let mut totals = vec![0usize; n_sp];
        let mut assigned = vec![0usize; n_sp];

        for (pid, &is_assigned) in assigned_mask.iter().enumerate() {
            let sp = proteomes.species_of(pid as u32) as usize;
            totals[sp] += 1;
            if is_assigned {
                assigned[sp] += 1;
            }
        }
        let mut builder = Builder::default();
        builder.push_record(
            ["Species", "Proteins", "Assigned", "Rate", "OGs"].map(|s| self.accent(s)),
        );

        for sp in 0..n_sp {
            let rate = if totals[sp] > 0 {
                100.0 * assigned[sp] as f64 / totals[sp] as f64
            } else {
                0.0
            };
            let rate_txt = format!("{rate:.1}%");
            let rate_cell = if rate >= 90.0 {
                self.green(rate_txt)
            } else {
                rate_txt
            };
            builder.push_record([
                proteomes.species_names[sp].clone(),
                fmt_count(totals[sp]),
                fmt_count(assigned[sp]),
                rate_cell,
                fmt_count(og_counts[sp]),
            ]);
        }

        let mut table = builder.build();
        table
            .with(Style::blank())
            .with(Modify::new(Columns::new(1..)).with(Alignment::right()));

        eprintln!("\n  {}", self.paint("Per-species summary").bold());
        for line in table.to_string().lines() {
            eprintln!(" {line}");
        }
    }
}

pub fn resolve_color(choice: ColorChoice, is_tty: bool) -> bool {
    match choice {
        ColorChoice::Always => true,
        ColorChoice::Never => false,
        ColorChoice::Auto => {
            if std::env::var_os("NO_COLOR").is_some() {
                return false;
            }
            if std::env::var("CLICOLOR_FORCE").is_ok_and(|v| v != "0") {
                return true;
            }
            is_tty
        }
    }
}

pub fn print_error(err: &anyhow::Error, choice: ColorChoice) {
    let use_color = resolve_color(choice, interactive());
    let msg = format!("{err:#}");
    let (main_msg, hint) = match msg.split_once("\nhint: ") {
        Some((m, h)) => (m, Some(h)),
        None => (msg.as_str(), None),
    };
    eprintln!(
        "{} {main_msg}",
        style("error:").red().bold().force_styling(use_color)
    );
    if let Some(h) = hint {
        eprintln!(
            "  {}",
            style(format!("hint: {h}")).dim().force_styling(use_color)
        );
    }
}

pub fn fmt_count(n: usize) -> String {
    HumanCount(n as u64).to_string()
}

pub(crate) fn quantity(n: usize, noun: &str) -> String {
    let suffix = if n == 1 { "" } else { "s" };
    format!("{} {noun}{suffix}", fmt_count(n))
}

pub fn fmt_duration(secs: f64) -> String {
    if secs < 0.01 {
        "<0.01s".into()
    } else if secs < 60.0 {
        format!("{secs:.2}s")
    } else {
        let total = secs.round() as u64;
        let mins = total / 60;
        let rem = total % 60;
        if mins < 60 {
            format!("{mins}m {rem:02}s")
        } else {
            let hrs = mins / 60;
            let rmins = mins % 60;
            format!("{hrs}h {rmins:02}m {rem:02}s")
        }
    }
}

pub fn fmt_mem(mb: f64) -> String {
    if mb >= 1024.0 {
        format!("{:.2} GiB", mb / 1024.0)
    } else {
        format!("{mb:.1} MiB")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn progress_keeps_the_last_two_columns_clear() {
        let bar = ProgressBar::hidden();
        bar.set_length(100);
        let mut ui = Ui {
            is_tty: true,
            use_color: false,
            quiet: false,
            verbose: false,
        };
        for color in [false, true] {
            ui.use_color = color;
            for columns in [40, 54, 64, 80, 100, 160] {
                let width = content_width(columns);
                let prefix = format!("  ⠹  {} ", ui.stage(2, "Build graph", width));
                for pos in [0, 9, 50, 100] {
                    bar.set_position(pos);
                    bar.update(|state| {
                        let space = width + 2 - measure_text_width(&prefix);
                        let meter = ui.meter(state, "SW rescue", space);
                        let line = format!("{prefix}{meter}");
                        assert!(measure_text_width(&line) <= usize::from(columns) - 2);
                        assert!(columns < 54 || line.contains("ETA"));
                    });
                }
            }
        }
    }

    #[test]
    fn meter_uses_half_cells_and_never_fakes_100_percent() {
        let ui = Ui {
            is_tty: true,
            use_color: false,
            quiet: false,
            verbose: false,
        };
        let bar = ProgressBar::hidden();
        bar.set_length(1000);
        let render = |pos: u64, detail: &str, space: usize| {
            bar.set_position(pos);
            let mut out = String::new();
            bar.update(|state| out = ui.meter(state, detail, space));
            out
        };

        let zero = render(0, "SW align", 79);
        assert!(!zero.contains('━') && !zero.contains('╸'));
        assert!(zero.contains("  0%"));

        let almost = render(999, "SW align", 79);
        assert!(almost.contains(" 99%"));
        assert!(almost.contains('╸'));

        let done = render(1000, "SW align", 79);
        assert!(done.contains("100%"));
        assert!(!done.contains('╸') && !done.contains('─'));

        let gpu_line = render(500, "SW rescue (GPU)", 79);
        let bar_cells = gpu_line
            .chars()
            .filter(|&c| matches!(c, '━' | '╸' | '─'))
            .count();
        assert!(bar_cells >= 40, "expected wide GPU bar, got {bar_cells}");
    }
}
