use std::fs;
use std::process::Command;

use tempfile::tempdir;

#[test]
fn short_help_fits_one_screen_and_long_help_keeps_advanced_options() {
    use clap::CommandFactory;
    let mut cli = orthopath::cli::Cli::command().term_width(80);
    let short = cli.render_help().to_string();
    assert!(short.lines().count() <= 24 && short.contains("--edges"));
    let long = cli.render_long_help().to_string();
    for flag in [
        "--tau",
        "--write-fasta",
        "--color",
        "--max-postings",
        "--shallow-scale",
        "--depth-pow",
    ] {
        assert!(!short.contains(flag) && long.contains(flag));
    }
}

#[test]
fn test_cli_end_to_end_directory_input() {
    let dir = tempdir().unwrap();
    let in_dir = dir.path().join("proteomes");
    let out_dir = dir.path().join("out");
    fs::create_dir_all(&in_dir).unwrap();

    // Two distinct 120aa conserved protein families across 3 species.
    let fam1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWE";
    let fam2 = "MSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIRRLARRGGVKRISGLIYEETRGVLKVFLENVIRDAVTYTEHAKRKTVTAMDVVYALKRQGRTLYGFGGMSGRGKGGKGLGKGGAK";

    let mutate = |s: &str, step: usize| -> String {
        s.bytes()
            .enumerate()
            .map(|(i, b)| {
                if i % step == 7 {
                    if b == b'A' { 'V' } else { 'A' }
                } else {
                    b as char
                }
            })
            .collect()
    };

    fs::write(
        in_dir.join("Human.faa"),
        format!(">H_fam1\n{fam1}\n>H_fam2\n{fam2}\n"),
    )
    .unwrap();
    fs::write(
        in_dir.join("Mouse.faa"),
        format!(
            ">M_fam1\n{}\n>M_fam2\n{}\n",
            mutate(fam1, 13),
            mutate(fam2, 13)
        ),
    )
    .unwrap();
    fs::write(
        in_dir.join("Fish.faa"),
        format!(
            ">F_fam1\n{}\n>F_fam2\n{}\n",
            mutate(fam1, 9),
            mutate(fam2, 9)
        ),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_orthopath");
    let run = Command::new(bin)
        .args([
            "-i",
            in_dir.to_str().unwrap(),
            "-o",
            out_dir.to_str().unwrap(),
            "--write-fasta",
            "--json",
            "--emit-pairs",
            "--save-edges",
        ])
        .env_remove("CLICOLOR_FORCE")
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success() && run.stdout.is_empty(), "{log}");
    assert!(log.contains(&out_dir.join("orthogroups.tsv").display().to_string()));
    assert!(log.contains("7 files + path_seqs/"));
    assert!(!log.contains(['\x1b', '╭', '│', '✓']));
    assert!(!log.contains("candidate pairs") && !log.contains("ogs.json"));
    assert!(out_dir.join("orthogroups.tsv").is_file());
    assert!(out_dir.join("ortholog_paths.tsv").is_file());
    assert!(out_dir.join("species_distances.tsv").is_file());
    assert!(out_dir.join("ortholog_pairs.tsv").is_file());
    assert!(out_dir.join("edges.bin").is_file());
    assert!(out_dir.join("ogs.json").is_file());
    assert!(out_dir.join("run_stats.json").is_file());

    let og_txt = fs::read_to_string(out_dir.join("orthogroups.tsv")).unwrap();
    let lines: Vec<&str> = og_txt.lines().collect();
    assert_eq!(
        lines.len(),
        3,
        "Expected header + 2 orthogroups, got:\n{og_txt}"
    );
    let paths_txt = fs::read_to_string(out_dir.join("ortholog_paths.tsv")).unwrap();
    let path_lines: Vec<&str> = paths_txt.lines().collect();
    assert!(
        path_lines[0].starts_with("Path\tOrthogroup\tNum_Seqs\t"),
        "Unexpected ortholog_paths.tsv header: {}",
        path_lines[0]
    );
    assert_eq!(path_lines[1].split('\t').nth(2), Some("3"));

    // Re-run via cached binary edges.bin to test zero-copy external edge loading.
    let out_dir2 = dir.path().join("out_from_bin");
    let status2 = Command::new(bin)
        .args([
            "-i",
            in_dir.to_str().unwrap(),
            "--edges",
            out_dir.join("edges.bin").to_str().unwrap(),
            "-o",
            out_dir2.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status2.success());
    let og_txt2 = fs::read_to_string(out_dir2.join("orthogroups.tsv")).unwrap();
    assert_eq!(
        og_txt, og_txt2,
        "Binary edge cache must reproduce identical OGs"
    );
    // The first run retains residues for FASTA. The cached run releases them before normalization.
    for file in ["ortholog_paths.tsv", "species_distances.tsv"] {
        assert_eq!(
            fs::read(out_dir.join(file)).unwrap(),
            fs::read(out_dir2.join(file)).unwrap(),
            "{file}"
        );
    }
    let cache = out_dir.join("edges.bin");
    let before = fs::read(&cache).unwrap();
    let original = out_dir.join("path_seqs/P0000001.faa");
    let seq = fs::read(&original).unwrap();
    fs::remove_file(&original).unwrap();
    let status = Command::new(bin)
        .arg("-i")
        .arg(&in_dir)
        .arg("--edges")
        .arg(&cache)
        .arg("-o")
        .arg(&out_dir)
        .args(["--save-edges", "--write-fasta"])
        .status()
        .unwrap();
    assert!(status.success());
    assert_eq!(before, fs::read(cache).unwrap());
    assert_eq!(seq, fs::read(original).unwrap());
}

#[test]
fn shared_index_preserves_jaccard_lengths_and_posting_limit() {
    use orthopath::graph::kmer::{KmerParams, SeedMode, find_candidates};
    use orthopath::io::fasta::load_proteomes;

    let dir = tempdir().unwrap();
    let path = dir.path().join("merged.faa");
    // A occurs in three proteins, V in two (repeated within A), C and G in one each.
    // Only V contributes to the intersection, all three codes per row to the lengths.
    fs::write(
        &path,
        ">A|a\naaaaaaXVVVVVVVVXCCCCCC*\n>B|b\nAAAAAAXVVVVVVXGGGGGG\n>C|c\nAAAAAA\n",
    )
    .unwrap();
    let inputs = [path];
    let proteins = load_proteomes(&inputs, "|").unwrap();
    for k in [5, 6] {
        let pairs = find_candidates(
            &proteins,
            &KmerParams {
                mode: SeedMode::Exact { k },
                min_jaccard: 0.2,
                max_postings: 2,
            },
        );
        assert_eq!(pairs.len(), 1);
        assert_eq!((pairs[0].u, pairs[0].v, pairs[0].jaccard), (0, 1, 0.2));
    }
}

#[test]
fn spaced_seed_cutoffs_follow_the_cli_mode() {
    use clap::Parser;
    use orthopath::cli::Cli;
    for (flags, expected) in [
        (&[][..], 0.012),
        (&["--sensitive"], 0.008),
        (&["--fast"], 0.015),
    ] {
        let cli = Cli::try_parse_from(
            ["orthopath", "-i", "input", "-o", "out"]
                .into_iter()
                .chain(flags.iter().copied()),
        )
        .unwrap();
        assert_eq!(cli.effective_min_jaccard(), expected);
    }
}

#[test]
fn sensitive_relaxes_only_the_candidate_cutoff() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("merged.faa");
    // One shared 5-mer out of 313 distinct keys, between the two cutoffs.
    let a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWEMSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIRRLARR";
    let b: String = a
        .chars()
        .enumerate()
        .map(|(i, x)| {
            if i % 5 == 0 && i != 0 {
                if x == 'A' { 'V' } else { 'A' }
            } else {
                x
            }
        })
        .collect();
    fs::write(&fa, format!(">A|a\n{a}\n>B|b\n{b}\n")).unwrap();

    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_orthopath"))
            .arg("-i")
            .arg(&fa)
            .arg("-o")
            .arg(dir.path().join("out"))
            .args(["-v", "-t", "1"])
            .args(args)
            .output()
            .unwrap()
    };
    for (args, expected) in [(&["-k", "5"][..], 0), (&["-k", "5", "--sensitive"][..], 1)] {
        let output = run(args);
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{log}");
        assert!(
            log.contains(&format!("k=5 candidate pairs: {expected}")),
            "{log}"
        );
    }
    let output_default = run(&[]);
    let log_default = String::from_utf8_lossy(&output_default.stderr);
    assert!(output_default.status.success(), "{log_default}");
    assert!(
        log_default.contains("m12(1110111) candidate pairs:"),
        "{log_default}"
    );
    for args in [&["--fast"][..], &["--no-refine"], &["--edges", "unused"]] {
        let mut flags = vec!["--sensitive"];
        flags.extend_from_slice(args);
        assert_eq!(run(&flags).status.code(), Some(2));
    }
}

#[test]
fn custom_min_jaccard_overrides_preset_and_validates_bounds() {
    use clap::Parser;
    use orthopath::cli::Cli;

    for (flags, expected) in [
        (&["--min-jaccard", "0.005"][..], 0.005),
        (&["--fast", "--min-jaccard", "0.02"][..], 0.02),
        (&["-k", "5", "--min-jaccard", "0.003"][..], 0.003),
        (&["--no-refine", "--min-jaccard", "0.05"][..], 0.05),
        (&["--min-jaccard", "1.0"][..], 1.0),
    ] {
        let cli = Cli::try_parse_from(
            ["orthopath", "-i", "input", "-o", "out"]
                .into_iter()
                .chain(flags.iter().copied()),
        )
        .unwrap();
        assert_eq!(cli.effective_min_jaccard(), expected);
    }

    for bad in [
        &["--min-jaccard", "0"][..],
        &["--min-jaccard", "-0.01"][..],
        &["--min-jaccard", "1.01"][..],
        &["--min-jaccard", "NaN"][..],
        &["--min-jaccard", "inf"][..],
        &["--min-jaccard", "0.01", "--sensitive"][..],
        &["--min-jaccard", "0.01", "--edges", "unused"][..],
    ] {
        assert!(
            Cli::try_parse_from(
                ["orthopath", "-i", "input", "-o", "out"]
                    .into_iter()
                    .chain(bad.iter().copied()),
            )
            .is_err(),
            "expected parse failure for {bad:?}"
        );
    }

    let dir = tempdir().unwrap();
    let fa = dir.path().join("merged.faa");
    let a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWEMSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIRRLARR";
    let b: String = a
        .chars()
        .enumerate()
        .map(|(i, x)| {
            if i % 5 == 0 && i != 0 {
                if x == 'A' { 'V' } else { 'A' }
            } else {
                x
            }
        })
        .collect();
    fs::write(&fa, format!(">A|a\n{a}\n>B|b\n{b}\n")).unwrap();

    for (cutoff, expected) in [("0.0025", 1), ("0.02", 0)] {
        let output = Command::new(env!("CARGO_BIN_EXE_orthopath"))
            .arg("-i")
            .arg(&fa)
            .arg("-o")
            .arg(dir.path().join(format!("out_{cutoff}")))
            .args(["-v", "-t", "1", "-k", "5", "--min-jaccard", cutoff])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{log}");
        assert!(
            log.contains(&format!("k=5 candidate pairs: {expected} (J >= {cutoff})")),
            "{log}"
        );
    }
}

#[test]
fn cli_color_quiet_verbose_and_nucleotide_warning() {
    let dir = tempdir().unwrap();
    let in_dir = dir.path().join("dna_in");
    fs::create_dir_all(&in_dir).unwrap();
    let dna = "ATGGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG".repeat(12);
    fs::write(in_dir.join("SpA.faa"), format!(">a1\n{dna}\n")).unwrap();
    fs::write(in_dir.join("SpB.faa"), format!(">b1\n{dna}\n")).unwrap();

    let bin = env!("CARGO_BIN_EXE_orthopath");

    // 1. --color never + -v: zero ANSI escapes, emits nucleotide warning and per-species table.
    let out_plain = Command::new(bin)
        .args([
            "-i",
            in_dir.to_str().unwrap(),
            "-o",
            dir.path().join("out_plain").to_str().unwrap(),
            "--color",
            "never",
            "-v",
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    let stderr_plain = String::from_utf8_lossy(&out_plain.stderr);
    assert!(out_plain.status.success(), "{stderr_plain}");
    assert!(
        !stderr_plain.contains('\x1b'),
        "unexpected ANSI escape: {stderr_plain}"
    );
    assert!(stderr_plain.contains("warning:"), "{stderr_plain}");
    assert!(stderr_plain.contains("species_distances.tsv"));
    assert!(!stderr_plain.contains(['╭', '│']));
    assert!(
        stderr_plain.contains("Per-species summary"),
        "{stderr_plain}"
    );

    // 2. --color always: includes ANSI color codes.
    let out_color = Command::new(bin)
        .args([
            "-i",
            in_dir.to_str().unwrap(),
            "-o",
            dir.path().join("out_color").to_str().unwrap(),
            "--color",
            "always",
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    let stderr_color = String::from_utf8_lossy(&out_color.stderr);
    assert!(out_color.status.success(), "{stderr_color}");
    assert!(
        stderr_color.contains('\x1b'),
        "expected ANSI escapes: {stderr_color}"
    );

    // 3. -q: completely silent stderr.
    let out_quiet = Command::new(bin)
        .args([
            "-i",
            in_dir.to_str().unwrap(),
            "-o",
            dir.path().join("out_quiet").to_str().unwrap(),
            "-q",
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    assert!(out_quiet.status.success());
    assert!(
        out_quiet.stderr.is_empty(),
        "expected empty stderr under -q"
    );
}

#[test]
fn external_edges_keep_best_hit_and_orient_blast_coverage() {
    use orthopath::io::{edges::load_external_edges, fasta::load_proteomes};

    let dir = tempdir().unwrap();
    let fasta = dir.path().join("merged.faa");
    fs::write(&fasta, ">A|a\nAAAAAAAAAA\n>B|b\nCCCCCCCCCCCCCCCCCCCC\n").unwrap();
    let proteins = load_proteomes(&[fasta], "|").unwrap();
    let file = dir.path().join("edges.tsv");
    let blast = concat!(
        "B|b\tA|a\t90\t10\t0\t0\t14\t5\t1\t8\t1e-5\t72\r\n",
        "A|a\tB|b\t90\t10\t0\t0\t1\t6\t1\t6\t1e-5\t60\n",
        "A|a\tB|b\t90\t10\t0\t0\t1\t6\t1\t6\t0.5\t99\n",
        "A|a\tB|b\tbad\n",
    );
    let diamond = concat!(
        "u\tv\tbitscore\tpident\tmin_cov\tmax_cov\tevalue\taln_len\tqlen\tslen\n",
        "A|a\tB|b\t72\t90\t0.5\t0.8\t1e-5\t10\t10\t20\n",
    );
    let sw = concat!(
        "u\tv\tjaccard\tsw_score\taln_len\tmatches\tqlen\tslen\torig_ident\tbitscore\tmin_cov\tmax_cov\n",
        "B|b\tA|a\t0.2\t100\t10\t9\t20\t10\t90\t72\t0.5\t0.8",
    );
    for (input, coverage) in [(blast, (0.8, 0.5)), (diamond, (0.5, 0.8)), (sw, (0.5, 0.8))] {
        fs::write(&file, input).unwrap();
        let edges = load_external_edges(&file, &proteins, 1e-3).unwrap();
        assert_eq!(edges.len(), 1);
        let edge = edges[0];
        assert_eq!((edge.u, edge.v, edge.score, edge.aln_len), (0, 1, 72.0, 10));
        assert_eq!((edge.cov_u, edge.cov_v), coverage);
    }
}

#[test]
fn advanced_thresholds_validate_ranges_and_modes() {
    use clap::Parser;
    use orthopath::cli::Cli;
    let parse = |flags: &[&str]| {
        Cli::try_parse_from(
            ["orthopath", "-i", "input", "-o", "out"]
                .into_iter()
                .chain(flags.iter().copied()),
        )
    };
    for args in [
        &["--max-postings", "1"][..],
        &["--two-hop-top-k", "1"],
        &["--max-pair-evalue", "0"],
        &["--max-pair-evalue", "NaN"],
        &["--min-coverage", "1.1"],
        &["--min-norm-weight", "inf"],
        &["--alpha", "NaN"],
        &["--root-floor", "1.1"],
        &["--shallow-scale", "-1"],
        &["--depth-pow", "0"],
        &["--max-sweeps", "-1"],
        &["--edges", "cache", "--max-postings", "1000"],
        &["--no-refine", "--min-coverage", "0.5"],
        &["--fast", "--two-hop-top-k", "20"],
        &["--strict-pairwise", "--root-floor", "0.6"],
    ] {
        assert!(parse(args).is_err(), "{args:?}");
    }
    let c = parse(&[
        "--max-sweeps",
        "0",
        "--min-norm-weight",
        "1.2",
        "--two-hop-top-k",
        "20",
        "--alpha",
        "1",
        "--root-floor",
        "0",
        "--shallow-scale",
        "0",
        "--depth-pow",
        "2",
    ])
    .unwrap();
    assert_eq!((c.max_sweeps, c.two_hop_top_k, c.depth_pow), (0, 20, 2.0));
}

#[test]
fn advanced_filters_apply_before_and_after_saving_edges() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("in.faa");
    let core = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALP";
    fs::write(
        &fa,
        format!(">A|a\n{core}AAAAAAAAAAAA\n>B|b\n{core}DDDDDDDDDDDD\n>C|c\n{core}WWWWWWWWWWWW\n"),
    )
    .unwrap();
    let run = |name: &str, flags: &[&str]| {
        let out = dir.path().join(name);
        let result = Command::new(env!("CARGO_BIN_EXE_orthopath"))
            .arg("-i")
            .arg(&fa)
            .arg("-o")
            .arg(&out)
            .args(["--json", "--save-edges", "-t", "1"])
            .args(flags)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let stats: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("run_stats.json")).unwrap()).unwrap();
        (
            stats["num_aligned_edges"].as_u64().unwrap(),
            stats["num_components"].as_u64().unwrap(),
        )
    };
    assert_eq!(run("base", &[]), (3, 1));
    assert_eq!(run("masked", &["--max-postings", "2"]), (0, 0));
    assert_eq!(run("weight", &["--min-norm-weight", "2"]), (3, 0));
    let cache = dir.path().join("base/edges.bin");
    for (label, key, value) in [
        ("cov", "--min-coverage", "1"),
        ("eval", "--max-pair-evalue", "1e-100"),
    ] {
        assert_eq!(run(label, &[key, value]), (0, 0));
        assert_eq!(
            run(
                &format!("{label}_cached"),
                &["--edges", cache.to_str().unwrap(), key, value]
            ),
            (3, 0)
        );
    }
}
