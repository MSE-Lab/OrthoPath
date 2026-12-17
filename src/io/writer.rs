use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use serde::Serialize;

use crate::stats::RunStats;
use crate::types::{InferenceResult, ProteomeSet};

#[derive(Debug, Clone, Copy)]
pub struct OutputOptions {
    pub write_fasta: bool,
    pub emit_pairs: bool,
    pub emit_json: bool,
}

// The CLI records final timings only after these files have been flushed.
pub(crate) fn write_results(
    out_dir: &Path,
    proteomes: &ProteomeSet,
    result: &InferenceResult,
    opts: OutputOptions,
    saved_edges: bool,
) -> Result<Vec<String>> {
    fs::create_dir_all(out_dir)
        .with_context(|| format!("Failed to create output directory: {}", out_dir.display()))?;

    let mut files = Vec::new();
    let mut output = |name: &str| {
        files.push(name.to_owned());
        out_dir.join(name)
    };
    write_orthogroups_tsv(&output("orthogroups.tsv"), proteomes, result)?;
    write_paths_tsv(&output("ortholog_paths.tsv"), proteomes, result)?;
    write_species_distances_tsv(&output("species_distances.tsv"), proteomes, result)?;
    if opts.emit_pairs {
        write_pairs_tsv(&output("ortholog_pairs.tsv"), proteomes, result)?;
    }
    if saved_edges {
        // The cache was written during graph construction, before the edges were released.
        output("edges.bin");
    }
    if opts.write_fasta {
        write_path_fastas(&output("path_seqs/"), proteomes, result)?;
    }
    if opts.emit_json {
        write_orthogroups_json(&output("ogs.json"), proteomes, result)?;
    }
    Ok(files)
}

fn create_writer(path: &Path) -> Result<BufWriter<File>> {
    let file =
        File::create(path).with_context(|| format!("Failed to create {}", path.display()))?;
    Ok(BufWriter::new(file))
}

fn write_header(w: &mut impl Write, prefix: &str, proteomes: &ProteomeSet) -> std::io::Result<()> {
    write!(w, "{prefix}")?;
    for species in &proteomes.species_names {
        write!(w, "\t{species}")?;
    }
    writeln!(w)
}

fn write_orthogroups_tsv(
    path: &Path,
    proteomes: &ProteomeSet,
    result: &InferenceResult,
) -> Result<()> {
    let mut w = create_writer(path)?;
    let n_sp = proteomes.num_species();

    write_header(&mut w, "Orthogroup", proteomes)?;

    let mut buckets: Vec<Vec<&str>> = vec![Vec::new(); n_sp];
    for og in &result.orthogroups {
        for b in &mut buckets {
            b.clear();
        }
        for &pid in &og.members {
            let sp = proteomes.species_of(pid) as usize;
            buckets[sp].push(&proteomes.protein_names[pid as usize]);
        }
        write!(w, "OG{:07}", og.id + 1)?;
        for b in &mut buckets {
            b.sort_unstable();
            write!(w, "\t")?;
            for (i, name) in b.iter().enumerate() {
                if i > 0 {
                    write!(w, ", ")?;
                }
                write!(w, "{name}")?;
            }
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn write_paths_tsv(path: &Path, proteomes: &ProteomeSet, result: &InferenceResult) -> Result<()> {
    let mut w = create_writer(path)?;
    let n_sp = proteomes.num_species();

    write_header(&mut w, "Path\tOrthogroup\tNum_Seqs", proteomes)?;

    let mut slots: Vec<Option<&str>> = vec![None; n_sp];
    for p in &result.paths {
        slots.fill(None);
        for &pid in &p.members {
            let sp = proteomes.species_of(pid) as usize;
            slots[sp] = Some(&proteomes.protein_names[pid as usize]);
        }
        write!(w, "P{:07}\t", p.id + 1)?;
        if let Some(og_id) = p.orthogroup_id {
            write!(w, "OG{:07}", og_id + 1)?;
        }
        write!(w, "\t{}", p.members.len())?;
        for slot in &slots {
            write!(w, "\t{}", slot.unwrap_or(""))?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn write_species_distances_tsv(
    path: &Path,
    proteomes: &ProteomeSet,
    result: &InferenceResult,
) -> Result<()> {
    let mut w = create_writer(path)?;
    let n_sp = proteomes.num_species();

    write_header(&mut w, "Species", proteomes)?;

    for (i, sp_name) in proteomes.species_names.iter().enumerate() {
        write!(w, "{sp_name}")?;
        for j in 0..n_sp {
            let d = result.species_distances.get(i as u16, j as u16);
            write!(w, "\t{d:.4}")?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    Ok(())
}

fn write_pairs_tsv(path: &Path, proteomes: &ProteomeSet, result: &InferenceResult) -> Result<()> {
    let mut w = create_writer(path)?;
    writeln!(w, "GeneA\tGeneB\tWeight")?;
    for pair in &result.pairs {
        writeln!(
            w,
            "{}\t{}\t{:.5}",
            proteomes.protein_names[pair.u as usize],
            proteomes.protein_names[pair.v as usize],
            pair.weight
        )?;
    }
    w.flush()?;
    Ok(())
}

fn write_path_fastas(dir: &Path, proteomes: &ProteomeSet, result: &InferenceResult) -> Result<()> {
    fs::create_dir_all(dir).with_context(|| format!("Failed to create {}", dir.display()))?;
    for p in &result.paths {
        let fpath = dir.join(format!("P{:07}.faa", p.id + 1));
        let mut w = create_writer(&fpath)?;
        for &pid in &p.members {
            writeln!(w, ">{}", proteomes.protein_names[pid as usize])?;
            let seq = proteomes.seq(pid);
            for chunk in seq.chunks(80) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
        w.flush()?;
    }
    Ok(())
}

#[derive(Serialize)]
struct JsonOrthogroup<'a> {
    id: String,
    members: Vec<&'a str>,
    paths: Vec<String>,
}

fn write_orthogroups_json(
    path: &Path,
    proteomes: &ProteomeSet,
    result: &InferenceResult,
) -> Result<()> {
    let ogs: Vec<JsonOrthogroup<'_>> = result
        .orthogroups
        .iter()
        .map(|og| JsonOrthogroup {
            id: format!("OG{:07}", og.id + 1),
            members: og
                .members
                .iter()
                .map(|&pid| proteomes.protein_names[pid as usize].as_str())
                .collect(),
            paths: og
                .path_ids
                .iter()
                .map(|&p| format!("P{:07}", p + 1))
                .collect(),
        })
        .collect();

    write_json(path, &ogs)
}

pub(crate) fn write_run_stats_json(out_dir: &Path, stats: &RunStats) -> Result<()> {
    write_json(&out_dir.join("run_stats.json"), stats)
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<()> {
    let mut writer = create_writer(path)?;
    serde_json::to_writer_pretty(&mut writer, value)?;
    writer.flush()?;
    Ok(())
}
