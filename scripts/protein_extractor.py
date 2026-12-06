#!/usr/bin/env python3
"""
Extract protein sequences from genomes.

Supports two modes:
  1. Annotated genomes: Parse .gff / .gbk files -> extract CDS translations
  2. Unannotated genomes: Run Prodigal for gene prediction

Output: JSON file mapping genome_id -> {protein_id -> sequence}
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple


# ---- Standard genetic code (NCBI) ----
DNA_TO_AA = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVNacgtryswkmbdhvn',
                           'TGCAYRSWMKVHDBNtgcayrswmkvhdbn')


def find_tool_in_conda_envs(tool_name: str) -> Optional[str]:
    """Find a tool in conda environments, return path or None."""
    # First try conda run to find in the expected env
    env_name = tool_name  # Use tool name as env name by default

    # Try conda run -n <env> which <tool>
    result = subprocess.run(
        ['conda', 'run', '-n', env_name, 'which', tool_name],
        capture_output=True, text=True
    )
    if result.returncode == 0 and result.stdout.strip():
        return result.stdout.strip()

    # Try finding in conda envs bin directories
    result = subprocess.run(
        ['conda', 'env', 'list', '--json'],
        capture_output=True, text=True
    )
    if result.returncode == 0:
        try:
            envs = json.loads(result.stdout)
            for env_path in envs.get('envs', []):
                bin_path = os.path.join(env_path, 'bin', tool_name)
                if os.name == 'nt':
                    bin_path += '.exe'
                if os.path.exists(bin_path):
                    return bin_path
                bin_path2 = os.path.join(env_path, 'bin', tool_name)
                if os.path.exists(bin_path2):
                    return bin_path2
        except Exception:
            pass

    return None


def resolve_prodigal(prodigal_path: Optional[str] = None) -> str:
    """Resolve prodigal path, searching conda envs if not found."""
    if prodigal_path is None:
        prodigal_path = 'prodigal'

    if os.path.exists(prodigal_path):
        return prodigal_path

    if os.path.basename(prodigal_path) == prodigal_path:
        # Try conda envs
        found = find_tool_in_conda_envs('prodigal')
        if found:
            return found
        # Fall back to PATH
        return shutil.which(prodigal_path) or prodigal_path

    return prodigal_path


def translate_cds(dna: str) -> str:
    """Translate a CDS DNA sequence using the standard genetic code."""
    dna = dna.upper().replace('U', 'T')
    protein = []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        codon = dna[i:i+3]
        aa = DNA_TO_AA.get(codon)
        if aa is not None:
            protein.append(aa)
        else:
            protein.append('X')
    return ''.join(protein)


def reverse_complement(seq: str) -> str:
    """Return reverse complement of a DNA sequence."""
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path: str) -> Dict[str, str]:
    """Read FASTA file, return {sequence_id -> sequence}."""
    sequences = {}
    current_id = None
    current_seq = []

    with open(path, 'r') as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith('>'):
                if current_id is not None:
                    sequences[current_id] = ''.join(current_seq)
                current_id = line[1:].strip().split()[0]
                current_seq = []
            else:
                current_seq.append(line.strip())

    if current_id is not None:
        sequences[current_id] = ''.join(current_seq)

    return sequences


def read_gff(path: str) -> Dict[str, List[dict]]:
    """
    Parse GFF3 file, return {contig_id -> [CDS feature list]}.
    Each CDS feature: {start, end, strand, transl_table (optional)}
    """
    features: Dict[str, List[dict]] = {}

    with open(path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip().split('\t')
            if len(fields) < 9:
                continue
            seqid, source, feature_type, start, end, score, strand, phase, attributes = fields

            if feature_type != 'CDS':
                continue

            attrs = {}
            for attr in attributes.split(';'):
                if '=' in attr:
                    key, val = attr.split('=', 1)
                    attrs[key] = val.replace('%20', ' ').replace('%09', '\t')

            features.setdefault(seqid, []).append({
                'start': int(start),
                'end': int(end),
                'strand': strand,
                'phase': phase,
                'attributes': attrs,
            })

    return features


def parse_location(loc: str):
    """解析 GenBank location 字符串（如 'complement(123..456)'），返回 (start, end, strand)。"""
    if not loc:
        return 0, 0, '+'
    strand = '-' if 'complement' in loc.lower() else '+'
    nums = re.findall(r'\d+', loc)
    if not nums:
        return 0, 0, strand
    return int(nums[0]), int(nums[-1]), strand


def read_genbank(path: str) -> Dict[str, List[dict]]:
    """
    Parse GenBank flat file, return {contig_id -> [CDS feature list]}.
    Each CDS feature: {start, end, strand, phase, attributes}
    """
    features: Dict[str, List[dict]] = {}
    current_seqid = None
    in_cds = False
    cds_location = ''
    cds_qualifiers = {}

    def append_cds():
        nonlocal in_cds
        if not cds_location:
            in_cds = False
            return
        start, end, strand = parse_location(cds_location)
        features.setdefault(current_seqid, []).append({
            'start': start,
            'end': end,
            'strand': strand,
            'phase': '0',
            'attributes': dict(cds_qualifiers),
        })
        in_cds = False

    with open(path, 'r') as f:
        for line in f:
            l = line.rstrip()

            if l.startswith('LOCUS '):
                parts = l.split()
                current_seqid = parts[1] if len(parts) >= 2 else None

            elif l.startswith('     CDS '):
                append_cds()
                in_cds = True
                cds_location = l[21:].strip().rstrip('.')
                cds_qualifiers = {}

            elif in_cds and l.startswith('                     '):
                # 21 空格的续行（qualifier 或 location 续行）
                content = l[21:].strip()
                if content.startswith('/') and '=' in content:
                    key, val = content[1:].split('=', 1)
                    cds_qualifiers[key] = val.strip('"')
                elif cds_location and content:
                    cds_location += content

            elif in_cds and l.strip():
                # 非 CDS、非续行的非空行 → 当前 CDS 结束
                append_cds()

    # 文件末尾的最后一个 CDS
    append_cds()

    return features


def extract_cds_translations(fasta_path: str, annotation_path: str) -> Dict[str, str]:
    """
    Extract CDS translations from an annotated genome.

    Args:
        fasta_path: Path to genome FASTA (.fna)
        annotation_path: Path to annotation (.gff or .gbk)

    Returns:
        Dict mapping protein_id -> amino acid sequence.
    """
    genomes = read_fasta(fasta_path)
    if not genomes:
        print(f"[ProteinExtractor] Warning: No sequences found in {fasta_path}")
        return {}

    # Try GFF first, then GenBank
    if annotation_path.endswith('.gff') or annotation_path.endswith('.gff3'):
        features = read_gff(annotation_path)
    elif annotation_path.endswith('.gbk') or annotation_path.endswith('.gbff'):
        features = read_genbank(annotation_path)
    else:
        print(f"[ProteinExtractor] Warning: Unknown annotation format: {annotation_path}")
        return {}

    proteins = {}
    protein_counter = 0

    for contig_id, contig_seq in genomes.items():
        contig_features = features.get(contig_id, [])
        for feat in contig_features:
            strand = feat['strand']
            start = feat['start'] - 1  # GFF is 1-based
            end = feat['end']
            attrs = feat.get('attributes', {})

            if start < 0 or end > len(contig_seq):
                continue

            cds_seq = contig_seq[start:end]
            if strand == '-':
                cds_seq = reverse_complement(cds_seq)

            protein = translate_cds(cds_seq)

            # Skip very short or stop-codon-only proteins
            if len(protein) < 10:
                continue

            protein_counter += 1
            pid = attrs.get('protein_id', attrs.get('Name', f'gene_{protein_counter}'))
            proteins[pid] = protein

    print(f"[ProteinExtractor] Extracted {len(proteins)} proteins from {fasta_path}")
    return proteins


def find_prodigal_in_env() -> str:
    """Find prodigal binary in prodigal conda environment."""
    return resolve_prodigal('prodigal')


def run_prodigal(fasta_path: str, output_dir: Optional[str] = None,
                 prodigal_path: Optional[str] = None) -> Dict[str, str]:
    """
    Run Prodigal to predict genes and extract protein sequences.

    Args:
        fasta_path: Path to genome FASTA
        output_dir: Directory for Prodigal output (temp if None)
        prodigal_path: Path to prodigal executable (auto-detected if None)

    Returns:
        Dict mapping protein_id -> amino acid sequence.
    """
    if prodigal_path is None:
        prodigal_path = find_prodigal_in_env()
    if output_dir is None:
        output_dir = tempfile.mkdtemp(prefix='prodigal_')
    else:
        os.makedirs(output_dir, exist_ok=True)

    genome_name = Path(fasta_path).stem
    faa_path = os.path.join(output_dir, f'{genome_name}.faa')
    gff_path = os.path.join(output_dir, f'{genome_name}.gff')

    prodigal_cmd = [
        prodigal_path,
        '-i', fasta_path,
        '-o', gff_path,
        '-a', faa_path,
        '-p', 'meta',  # auto-detect single/meta mode
        '-q',  # quiet
    ]

    print(f"[ProteinExtractor] Running Prodigal on {fasta_path}...")
    try:
        result = subprocess.run(
            prodigal_cmd,
            capture_output=True,
            text=True,
            timeout=300,
        )
        if result.returncode != 0:
            print(f"[ProteinExtractor] Prodigal stderr: {result.stderr}")
            if os.path.exists(output_dir) and output_dir.startswith(tempfile.gettempdir()):
                shutil.rmtree(output_dir, ignore_errors=True)
            return {}
    except FileNotFoundError:
        print(f"[ProteinExtractor] Error: Prodigal not found at '{prodigal_path}'")
        print(f"[ProteinExtractor] Please install Prodigal or provide path via --prodigal")
        if os.path.exists(output_dir) and output_dir.startswith(tempfile.gettempdir()):
            shutil.rmtree(output_dir, ignore_errors=True)
        return {}
    except subprocess.TimeoutExpired:
        print(f"[ProteinExtractor] Prodigal timed out for {fasta_path}")
        if os.path.exists(output_dir) and output_dir.startswith(tempfile.gettempdir()):
            shutil.rmtree(output_dir, ignore_errors=True)
        return {}

    proteins = read_fasta(faa_path)

    # Cleanup temp dir
    if output_dir.startswith(tempfile.gettempdir()):
        shutil.rmtree(output_dir, ignore_errors=True)

    print(f"[ProteinExtractor] Prodigal predicted {len(proteins)} proteins from {fasta_path}")
    return proteins


def extract_proteins_from_genome(
    genome_path: str,
    annotation_path: Optional[str] = None,
    prodigal_path: Optional[str] = None,
    skip_prodigal: bool = False,
) -> Dict[str, str]:
    """
    Extract protein sequences from a single genome.

    Args:
        genome_path: Path to genome FASTA (.fna)
        annotation_path: Path to annotation file (.gff or .gbk), optional
        prodigal_path: Path to Prodigal executable (auto-detected if None)
        skip_prodigal: If True, skip genomes without annotations (return empty)

    Returns:
        Dict mapping protein_id -> amino acid sequence.
    """
    genome_name = Path(genome_path).stem

    if annotation_path and os.path.exists(annotation_path):
        print(f"[ProteinExtractor] Using annotation: {annotation_path}")
        return extract_cds_translations(genome_path, annotation_path)
    elif skip_prodigal:
        print(f"[ProteinExtractor] Skipping (no annotation, --skip-prodigal): {genome_name}")
        return {}
    else:
        print(f"[ProteinExtractor] No annotation found, running Prodigal...")
        return run_prodigal(genome_path, prodigal_path=prodigal_path)


def batch_extract(
    genomes: List[Tuple[str, Optional[str]]],
    output_json: str,
    prodigal_path: Optional[str] = None,
    min_proteins: int = 10,
    threads: int = 4,
    skip_prodigal: bool = False,
) -> Dict[str, Dict[str, str]]:
    """
    Extract proteins from multiple genomes in parallel.

    Args:
        genomes: List of (genome_path, annotation_path) tuples
        output_json: Path to save the JSON output
        prodigal_path: Path to Prodigal (auto-detected if None)
        min_proteins: Minimum proteins required to keep a genome
        threads: Number of parallel threads for Prodigal

    Returns:
        Dict {genome_id: {protein_id: sequence}}
    """
    if prodigal_path is None:
        prodigal_path = find_prodigal_in_env()

    all_proteins: Dict[str, Dict[str, str]] = {}
    completed = 0
    total = len(genomes)

    def process_genome(args):
        idx, (genome_path, annotation_path) = args
        genome_id = Path(genome_path).stem
        proteins = extract_proteins_from_genome(genome_path, annotation_path, prodigal_path=prodigal_path, skip_prodigal=skip_prodigal)
        return genome_id, proteins

    print(f"[ProteinExtractor] Processing {total} genomes with {threads} threads...")

    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(process_genome, (i, g)): g for i, g in enumerate(genomes)}

        for future in as_completed(futures):
            completed += 1
            try:
                genome_id, proteins = future.result()
                if len(proteins) < min_proteins:
                    print(f"[ProteinExtractor] [{completed}/{total}] {genome_id}: only {len(proteins)} proteins (min={min_proteins}), skipping.")
                    continue
                all_proteins[genome_id] = proteins
                print(f"[ProteinExtractor] [{completed}/{total}] {genome_id}: {len(proteins)} proteins")
            except Exception as e:
                genome_path = futures[future][0]
                print(f"[ProteinExtractor] [{completed}/{total}] Error processing {genome_path}: {e}")

    print(f"[ProteinExtractor] Total genomes with proteins: {len(all_proteins)}")

    # Save
    os.makedirs(os.path.dirname(output_json) or '.', exist_ok=True)
    with open(output_json, 'w') as f:
        json.dump(all_proteins, f, indent=2)

    print(f"[ProteinExtractor] Protein data saved to {output_json}")
    return all_proteins


def main():
    parser = argparse.ArgumentParser(
        description='Extract protein sequences from genomes (GFF or Prodigal).'
    )
    parser.add_argument('--genome', help='Single genome FASTA path')
    parser.add_argument('--annotation', help='Annotation file (.gff or .gbk) for the genome')
    parser_formats = parser.add_mutually_exclusive_group(required=True)
    parser_formats.add_argument('--genomes-list', help='File listing (genome,annotation) per line, tab-separated')
    parser_formats.add_argument('--genomes-dir', help='Directory of genome FASTA files (no annotations)')
    parser.add_argument('--output-json', required=True, help='Output JSON path')
    parser.add_argument('--prodigal', default=None,
                        help='Path to Prodigal executable (default: auto-detect from prodigal env)')
    parser.add_argument('--min-proteins', type=int, default=10,
                        help='Minimum proteins per genome (default: 10)')
    parser.add_argument('--threads', type=int, default=4,
                        help='Number of parallel threads for Prodigal (default: 4)')
    parser.add_argument('--skip-prodigal', action='store_true',
                        help='Skip genomes without annotations (do not run Prodigal)')

    args = parser.parse_args()

    genomes: List[Tuple[str, Optional[str]]] = []

    if args.genome:
        genomes = [(args.genome, args.annotation)]
    elif args.genomes_list:
        with open(args.genomes_list, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = line.split('\t')
                genome_path = parts[0].strip()
                annotation_path = parts[1].strip() if len(parts) > 1 else ''
                genomes.append((genome_path, annotation_path if annotation_path else None))
    elif args.genomes_dir:
        for f in sorted(Path(args.genomes_dir).glob('*.fna')):
            genomes.append((str(f), None))
        for f in sorted(Path(args.genomes_dir).glob('*.fa')):
            if str(f) not in [g[0] for g in genomes]:
                genomes.append((str(f), None))
        for f in sorted(Path(args.genomes_dir).glob('*.fasta')):
            if str(f) not in [g[0] for g in genomes]:
                genomes.append((str(f), None))
    else:
        print("Error: specify either --genome or --genomes-list or --genomes-dir")
        sys.exit(1)

    if not genomes:
        print("Error: No genomes to process")
        sys.exit(1)

    batch_extract(
        genomes,
        args.output_json,
        prodigal_path=args.prodigal,
        min_proteins=args.min_proteins,
        threads=args.threads,
        skip_prodigal=args.skip_prodigal,
    )


if __name__ == '__main__':
    main()
