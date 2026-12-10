use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use compact_str::CompactString;
use foldhash::{HashMap, HashMapExt, HashSet, HashSetExt};
use needletail::parse_fastx_file;

use crate::types::{ProteinId, ProteomeSet, SpeciesId};

const FASTA_EXTS: &[&str] = &[".faa", ".fa", ".fasta", ".pep"];
const COMPRESS_EXTS: &[&str] = &[".gz", ".bz2", ".zst", ".xz"];

/// Strip optional compression suffix then FASTA suffix, returning the species stem if matched.
fn strip_fasta_ext(fname: &str) -> Option<&str> {
    let lower = fname.to_ascii_lowercase();
    let end = COMPRESS_EXTS
        .iter()
        .find(|&&ext| lower.ends_with(ext))
        .map_or(fname.len(), |ext| fname.len() - ext.len());
    let stem = &fname[..end];
    let lower_stem = &lower[..end];
    FASTA_EXTS
        .iter()
        .find(|&&ext| lower_stem.ends_with(ext))
        .map(|ext| &stem[..stem.len() - ext.len()])
}

fn is_fasta_file(path: &Path) -> bool {
    path.is_file()
        && path
            .file_name()
            .and_then(|s| s.to_str())
            .is_some_and(|name| !name.starts_with('.') && strip_fasta_ext(name).is_some())
}

fn species_name_from_path(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown");
    if let Some(stem) = strip_fasta_ext(fname) {
        return stem.to_string();
    }
    let lower = fname.to_ascii_lowercase();
    let end = COMPRESS_EXTS
        .iter()
        .find(|&&ext| lower.ends_with(ext))
        .map_or(fname.len(), |ext| fname.len() - ext.len());
    fname[..end].to_string()
}

fn collect_dir_fastas(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .with_context(|| format!("Failed to read input directory: {}", dir.display()))?
        .filter_map(|e| e.ok().map(|de| de.path()))
        .filter(|p| is_fasta_file(p))
        .collect();
    files.sort();
    Ok(files)
}

fn estimate_seq_bytes(files: &[PathBuf]) -> usize {
    files
        .iter()
        .map(|p| {
            let sz = std::fs::metadata(p).map(|m| m.len() as usize).unwrap_or(0);
            let is_compressed = p.to_str().is_some_and(|s| {
                let lower = s.to_ascii_lowercase();
                COMPRESS_EXTS.iter().any(|ext| lower.ends_with(ext))
            });
            if is_compressed {
                sz.saturating_mul(2)
            } else {
                sz * 8 / 10
            }
        })
        .sum()
}

fn append_sequence(raw: &[u8], buf: &mut Vec<u8>, offsets: &mut Vec<usize>) -> bool {
    let start = buf.len();
    buf.extend(
        raw.iter()
            .copied()
            .filter(u8::is_ascii_alphabetic)
            .map(|b| b.to_ascii_uppercase()),
    );
    let len = buf.len() - start;
    if len == 0 {
        return false;
    }
    offsets.push(offsets.last().unwrap() + len);
    true
}

fn header_token<'a>(id_bytes: &'a [u8], file: &Path) -> Result<&'a str> {
    let header = std::str::from_utf8(id_bytes)
        .with_context(|| format!("Non-UTF8 header in {}", file.display()))?;
    Ok(header.split_ascii_whitespace().next().unwrap_or("").trim())
}

/// Load proteomes from a directory, multiple FASTA files, or a single merged FASTA.
pub fn load_proteomes(inputs: &[PathBuf], sep: &str) -> Result<ProteomeSet> {
    if inputs.is_empty() {
        bail!("No input paths provided");
    }

    // Single non-directory file -> merged FASTA (`Species<sep>GeneID`).
    if inputs.len() == 1 && !inputs[0].is_dir() {
        let single = &inputs[0];
        if !single.is_file() {
            bail!("Input file does not exist: {}", single.display());
        }
        return load_merged_proteome(single, sep);
    }

    // One or more directories/files -> expand directories, treat each file as one species.
    let mut files = Vec::with_capacity(inputs.len());
    for p in inputs {
        if p.is_dir() {
            files.extend(collect_dir_fastas(p)?);
        } else if p.is_file() {
            files.push(p.clone());
        } else {
            bail!("Input path does not exist: {}", p.display());
        }
    }
    if files.len() < 2 {
        bail!(
            "Found only {} FASTA file(s); at least 2 species are required",
            files.len()
        );
    }
    load_multi_file_proteomes(&files)
}

fn load_multi_file_proteomes(files: &[PathBuf]) -> Result<ProteomeSet> {
    let mut species_names: Vec<String> = Vec::with_capacity(files.len());
    let mut sp_seen: HashSet<String> = HashSet::with_capacity(files.len());
    let mut protein_names: Vec<CompactString> = Vec::new();
    let mut protein_species: Vec<SpeciesId> = Vec::new();
    let mut seq_buf: Vec<u8> = Vec::with_capacity(estimate_seq_bytes(files));
    let mut seq_offsets: Vec<usize> = vec![0];

    for file in files {
        let sp_name = species_name_from_path(file);
        if !sp_seen.insert(sp_name.clone()) {
            bail!(
                "Duplicate species name '{}' derived from {}",
                sp_name,
                file.display()
            );
        }
        let sp_id: SpeciesId = species_names
            .len()
            .try_into()
            .context("Number of species exceeds u16::MAX (65535)")?;
        species_names.push(sp_name.clone());

        let mut local_seen: HashSet<CompactString> = HashSet::new();
        let mut reader = parse_fastx_file(file)
            .with_context(|| format!("Failed to open FASTA file: {}", file.display()))?;

        while let Some(rec) = reader.next() {
            let rec =
                rec.with_context(|| format!("Malformed FASTA record in {}", file.display()))?;
            let raw_id = header_token(rec.id(), file)?;
            if raw_id.is_empty() {
                continue;
            }
            let pid_str = CompactString::new(raw_id);
            if !local_seen.insert(pid_str.clone()) {
                bail!(
                    "Duplicate protein ID '{}' inside species '{}' ({})",
                    raw_id,
                    sp_name,
                    file.display()
                );
            }
            if !append_sequence(&rec.seq(), &mut seq_buf, &mut seq_offsets) {
                // Skip empty sequences gracefully.
                continue;
            }
            protein_names.push(pid_str);
            protein_species.push(sp_id);
        }
    }

    if protein_names.is_empty() {
        bail!(
            "No valid protein sequences found across {} files",
            files.len()
        );
    }
    let _: ProteinId = protein_names
        .len()
        .try_into()
        .context("Total protein count exceeds u32::MAX")?;

    Ok(ProteomeSet {
        species_names,
        protein_names,
        protein_species,
        seq_buf,
        seq_offsets,
    })
}

fn load_merged_proteome(file: &Path, sep: &str) -> Result<ProteomeSet> {
    if sep.is_empty() {
        bail!("Species separator --sep cannot be empty for single-file FASTA input");
    }

    let mut sp_map: HashMap<String, SpeciesId> = HashMap::new();
    let mut species_names: Vec<String> = Vec::new();
    let mut protein_names: Vec<CompactString> = Vec::new();
    let mut protein_species: Vec<SpeciesId> = Vec::new();
    let mut seq_buf: Vec<u8> = Vec::with_capacity(estimate_seq_bytes(&[file.to_path_buf()]));
    let mut seq_offsets: Vec<usize> = vec![0];
    let mut seen_full: HashSet<CompactString> = HashSet::new();

    let mut reader = parse_fastx_file(file)
        .with_context(|| format!("Failed to open FASTA file: {}", file.display()))?;

    while let Some(rec) = reader.next() {
        let rec = rec.with_context(|| format!("Malformed FASTA record in {}", file.display()))?;
        let full_id = header_token(rec.id(), file)?;
        if full_id.is_empty() {
            continue;
        }
        let Some((sp_str, _gene_str)) = full_id.split_once(sep) else {
            bail!(
                "header '{}' in {} has no species separator '{}'\nhint: pass a directory of per-species FASTA files, or set --sep",
                full_id,
                file.display(),
                sep
            );
        };
        let full_compact = CompactString::new(full_id);
        if !seen_full.insert(full_compact.clone()) {
            bail!("Duplicate protein ID '{}' in {}", full_id, file.display());
        }

        let sp_id = if let Some(&id) = sp_map.get(sp_str) {
            id
        } else {
            let id: SpeciesId = species_names
                .len()
                .try_into()
                .context("Number of species exceeds u16::MAX (65535)")?;
            species_names.push(sp_str.to_string());
            sp_map.insert(sp_str.to_string(), id);
            id
        };

        if !append_sequence(&rec.seq(), &mut seq_buf, &mut seq_offsets) {
            continue;
        }
        // Keep full header as protein name in merged mode so external edge tables match verbatim.
        protein_names.push(full_compact);
        protein_species.push(sp_id);
    }

    if species_names.len() < 2 {
        bail!(
            "Parsed only {} species from {} using --sep '{}'; at least 2 species are required",
            species_names.len(),
            file.display(),
            sep
        );
    }
    let _: ProteinId = protein_names
        .len()
        .try_into()
        .context("Total protein count exceeds u32::MAX")?;

    // Reorder species alphabetically for deterministic output columns.
    let mut order: Vec<usize> = (0..species_names.len()).collect();
    order.sort_by(|&a, &b| species_names[a].cmp(&species_names[b]));
    let mut remap = vec![0u16; species_names.len()];
    let mut sorted_species = Vec::with_capacity(species_names.len());
    for (new_idx, &old_idx) in order.iter().enumerate() {
        remap[old_idx] = new_idx as SpeciesId;
        sorted_species.push(species_names[old_idx].clone());
    }
    for sp in &mut protein_species {
        *sp = remap[*sp as usize];
    }

    Ok(ProteomeSet {
        species_names: sorted_species,
        protein_names,
        protein_species,
        seq_buf,
        seq_offsets,
    })
}

/// Detect species whose sampled sequences look like nucleotide (DNA/RNA) rather than protein FASTA.
pub fn detect_nucleotide_like_species(proteomes: &ProteomeSet) -> Vec<(String, f64)> {
    const SAMPLE_SEQS: usize = 500;
    const SAMPLE_RESIDUES: usize = 50_000;
    const MIN_RESIDUES: usize = 1_000;
    const NUC_THRESHOLD: f64 = 0.95;

    let n_sp = proteomes.num_species();
    let mut seq_seen = vec![0usize; n_sp];
    let mut tot_res = vec![0usize; n_sp];
    let mut nuc_res = vec![0usize; n_sp];

    for pid in 0..proteomes.num_proteins() {
        let sp = proteomes.species_of(pid as u32) as usize;
        if seq_seen[sp] >= SAMPLE_SEQS || tot_res[sp] >= SAMPLE_RESIDUES {
            continue;
        }
        seq_seen[sp] += 1;
        let seq = proteomes.seq(pid as u32);
        tot_res[sp] += seq.len();
        nuc_res[sp] += seq
            .iter()
            .filter(|&&b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'U' | b'N'))
            .count();
    }

    let mut flagged = Vec::new();
    for sp in 0..n_sp {
        if tot_res[sp] >= MIN_RESIDUES {
            let frac = nuc_res[sp] as f64 / tot_res[sp] as f64;
            if frac >= NUC_THRESHOLD {
                flagged.push((proteomes.species_names[sp].clone(), frac));
            }
        }
    }
    flagged
}
