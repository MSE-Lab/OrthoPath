#!/usr/bin/env python3
"""
OrthoPath - End-to-end phylogenomic pipeline.

Workflow:
  1. OrthoPath classify -> find nearest reference genomes
  2. Extract protein sequences from candidate genomes
  3. Protein k-mer clustering -> identify core proteins
  4. MSA with MAFFT (external tool)
  5. Build phylogeny with IQ-TREE (external tool)

Example:
  python scripts/orthopath.py \\
      --query query_genome.fna \\
      --db reference_db.bin \\
      --output output_dir \\
      --nearest-n 30 \\
      --protein-k 7 \\
      --core-coverage 0.90
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

VERSION = '0.1.0'

# Map tools to their conda environment names
CONDA_ENV_TOOLS = {
    'prodigal': 'prodigal',
    'mafft': 'mafft',
    'iqtree': 'iqtree2',  # Also try iqtree3
    'iqtree2': 'iqtree2',
    'iqtree3': 'iqtree3',
    'fasttree': 'fasttree',
    'clustalo': 'clustalo',
    'muscle': 'muscle',
}


def find_tool_in_conda_envs(tool_name: str) -> Optional[str]:
    """Find a tool in conda environments, return path or None."""
    # First try conda run to find in the expected env
    env_name = CONDA_ENV_TOOLS.get(tool_name, tool_name)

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
                # Also check without .exe on Windows
                bin_path2 = os.path.join(env_path, 'bin', tool_name)
                if os.path.exists(bin_path2):
                    return bin_path2
        except json.JSONDecodeError:
            pass

    return None


def resolve_tool(tool_name: str, user_path: Optional[str] = None) -> str:
    """Resolve tool path, searching conda envs if not found in PATH."""
    # If user provided a path, check if it exists
    if user_path:
        if os.path.exists(user_path):
            return user_path
        # Maybe it's just a name, try finding it
        if os.path.basename(user_path) == user_path:
            found = find_tool_in_conda_envs(user_path)
            if found:
                return found
            # Fall back to PATH
            return shutil.which(user_path) or user_path
        return user_path

    # Check if it's in PATH
    found_in_path = shutil.which(tool_name)
    if found_in_path:
        return found_in_path

    # Try conda envs
    found_in_env = find_tool_in_conda_envs(tool_name)
    if found_in_env:
        return found_in_env

    # Try iqtree aliases
    if tool_name == 'iqtree':
        for alias in ['iqtree2', 'iqtree3', 'iqtree']:
            found = find_tool_in_conda_envs(alias)
            if found:
                return found

    return tool_name  # Return original name and let it fail naturally


# ---- Shell helpers ----

def run_cmd(cmd: List[str], cwd: Optional[str] = None, timeout: int = 3600) -> subprocess.CompletedProcess:
    """Run a command, print it, and raise on failure."""
    print(f"[OrthoPath] Running: {' '.join(str(c) for c in cmd)}")
    result = subprocess.run(
        cmd,
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    if result.returncode != 0:
        print(f"[OrthoPath] Command failed with code {result.returncode}")
        if result.stdout:
            print(f"[OrthoPath] STDOUT:\n{result.stdout}")
        if result.stderr:
            print(f"[OrthoPath] STDERR:\n{result.stderr}")
        raise RuntimeError(f"Command failed: {' '.join(str(c) for c in cmd)}")
    return result


# ---- Step 1: Find nearest genomes ----

def step1_find_nearest(
    query_path: str,
    db_path: str,
    output_dir: str,
    top_n: int,
    omegamash_path: str = 'omegamash',
) -> List[str]:
    """Run OrthoPath classify to find nearest reference genomes."""
    print("\n" + "=" * 60)
    print("STEP 1: Finding nearest reference genomes")
    print("=" * 60)

    candidates_path = os.path.join(output_dir, 'step1_candidates.json')
    legacy_path = os.path.join(output_dir, 'step1_candidates.tsv')

    cmd = [
        omegamash_path, 'classify',
        '--query', query_path,
        '--db', db_path,
        '--json', candidates_path,
        '--legacy', legacy_path,
        '--top-n', str(top_n),
    ]

    run_cmd(cmd)

    # Parse candidates
    with open(candidates_path, 'r') as f:
        data = json.load(f)

    genome_paths = []
    for item in data.get('candidates', []):
        genome_paths.append(item['reference'])

    print(f"[Step1] Found {len(genome_paths)} candidate genomes")

    # Copy candidates to working directory
    candidates_dir = os.path.join(output_dir, 'candidate_genomes')
    os.makedirs(candidates_dir, exist_ok=True)

    copied = []
    for path in genome_paths:
        if os.path.exists(path):
            dest = os.path.join(candidates_dir, os.path.basename(path))
            shutil.copy2(path, dest)
            copied.append(dest)
        else:
            print(f"[Step1] Warning: Genome not found: {path}")

    print(f"[Step1] Copied {len(copied)} candidate genomes to {candidates_dir}")
    return copied


# ---- Step 2: Extract protein sequences ----

def step2_extract_proteins(
    candidate_genomes: List[str],
    query_path: str,
    output_dir: str,
    protein_extractor_path: str = 'python',
    prodigal_path: str = 'prodigal',
    threads: int = 4,
) -> str:
    """Extract protein sequences from all candidate genomes + query."""
    print("\n" + "=" * 60)
    print("STEP 2: Extracting protein sequences")
    print("=" * 60)

    # Auto-resolve prodigal
    prodigal_path = resolve_tool('prodigal', prodigal_path)
    print(f"[Step2] Using Prodigal: {prodigal_path}")

    all_genomes = candidate_genomes + [query_path]

    # Create genome list for batch extraction
    genomes_list_path = os.path.join(output_dir, 'genomes_list.txt')
    with open(genomes_list_path, 'w') as f:
        for g in all_genomes:
            f.write(f"{g}\t\n")  # No annotation

    proteins_json = os.path.join(output_dir, 'step2_proteins.json')

    extractor_script = os.path.join(
        os.path.dirname(__file__),
        'protein_extractor.py'
    )
    if not os.path.exists(extractor_script):
        extractor_script = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            'protein_extractor.py'
        )

    cmd = [
        protein_extractor_path, extractor_script,
        '--genomes-list', genomes_list_path,
        '--output-json', proteins_json,
        '--prodigal', prodigal_path,
        '--min-proteins', '10',
        '--threads', str(threads),
    ]

    try:
        run_cmd(cmd, timeout=7200)
    except Exception as e:
        print(f"[Step2] Protein extraction failed: {e}")

    if not os.path.exists(proteins_json) or os.path.getsize(proteins_json) < 10:
        print("[Step2] Warning: Protein extraction produced no results.")
        print("[Step2] Make sure Prodigal is installed or provide annotated genomes (.gff/.gbk)")

    return proteins_json


# ---- Step 3: Protein k-mer clustering ----

def step3_cluster_proteins(
    proteins_json: str,
    output_dir: str,
    protein_clusterer_path: str = 'protein-cluster',
    k: int = 7,
    similarity_threshold: float = 0.3,
    min_coverage: float = 0.90,
    threads: int = 4,
) -> str:
    """Cluster proteins and identify core proteins using the C++ protein-cluster tool."""
    print("\n" + "=" * 60)
    print("STEP 3: Protein k-mer clustering (finding core proteins)")
    print("=" * 60)

    core_families_json = os.path.join(output_dir, 'step3_core_proteins.json')

    cmd = [
        protein_clusterer_path,
        '--input', proteins_json,
        '--output', core_families_json,
        '--k', str(k),
        '--similarity', str(similarity_threshold),
        '--min-coverage', str(min_coverage),
        '--threads', str(threads),
    ]

    run_cmd(cmd, timeout=7200)

    return core_families_json


# ---- Step 4: Multiple Sequence Alignment ----

def step4_msa(
    core_families_json: str,
    proteins_json: str,
    output_dir: str,
    mafft_path: str = 'mafft',
    threads: int = 4,
) -> Dict[str, str]:
    """
    Align each core protein family with MAFFT.
    Returns dict of family_id -> alignment_fasta_path.
    """
    print("\n" + "=" * 60)
    print("STEP 4: Multiple Sequence Alignment (MAFFT)")
    print("=" * 60)

    # Auto-resolve mafft
    mafft_path = resolve_tool('mafft', mafft_path)

    if not os.path.exists(mafft_path) and not shutil.which(mafft_path):
        print(f"[Step4] Error: MAFFT not found at '{mafft_path}'")
        print("[Step4] Please install MAFFT or provide the correct path.")
        print("[Step4] Download: https://mafft.cbrc.jp/alignment/software/")
        sys.exit(1)

    with open(core_families_json, 'r') as f:
        families = json.load(f)

    with open(proteins_json, 'r') as f:
        all_proteins = json.load(f)

    msa_dir = os.path.join(output_dir, 'step4_msa_alignments')
    os.makedirs(msa_dir, exist_ok=True)

    alignment_files = {}

    for i, family in enumerate(families):
        fid = family['family_id']
        rep_pid = family['representative_protein']
        rep_seq = family['representative_sequence']

        # Build FASTA with all members
        fasta_path = os.path.join(msa_dir, f'family_{fid}.fa')
        with open(fasta_path, 'w') as f:
            # Write representative first
            f.write(f">rep:{rep_pid}\n{rep_seq}\n")
            # Write other members（跳过代表蛋白，避免重复）
            for member in family['members']:
                pid = member['protein_id']
                gid = member['genome_id']
                if pid == rep_pid:
                    continue
                # Find sequence in proteins_json
                seq = ''
                if gid in all_proteins and pid in all_proteins[gid]:
                    seq = all_proteins[gid][pid]
                elif pid in all_proteins:
                    seq = all_proteins[pid]
                if seq:
                    f.write(f">{gid}:{pid}\n{seq}\n")

        # Align with MAFFT
        aln_path = os.path.join(msa_dir, f'family_{fid}_aln.fa')
        cmd = [
            mafft_path,
            '--auto',
            '--thread', str(threads),
            '--quiet',
            fasta_path,
        ]

        try:
            result = run_cmd(cmd, timeout=600)
            with open(aln_path, 'w') as f:
                f.write(result.stdout)
            alignment_files[fid] = aln_path
        except Exception as e:
            print(f"[Step4] Warning: MAFFT failed for family {fid}: {e}")
            continue

        if (i + 1) % 10 == 0:
            print(f"[Step4] Aligned {i+1}/{len(families)} families...")

    # Check if any families were found
    if not alignment_files:
        print("[Step4] Warning: No protein families to align. Check step3 output.")
        print("[Step4] This may indicate:")
        print("  - Proteins are too divergent (try lower --similarity-threshold)")
        print("  - Too few genomes in the candidate set")
        print("  - Proteins are very short")
        return {}

    print(f"[Step4] MSA complete: {len(alignment_files)}/{len(families)} families aligned")

    # Concatenate all alignments
    concat_fa = os.path.join(output_dir, 'step4_concat_alignment.fa')
    concat_phylip = os.path.join(output_dir, 'step4_concat_alignment.phy')

    result = _concatenate_alignments(alignment_files, concat_fa, concat_phylip)
    if result is None:
        print("[Step4] Warning: Failed to concatenate alignments")
        return {}

    return alignment_files


def _concatenate_alignments(
    alignment_files: Dict[int, str],
    concat_fa_path: str,
    concat_phy_path: str,
) -> Optional[Tuple[str, str]]:
    """
    Concatenate individual protein alignments into a supermatrix.
    Returns paths to the concatenated FASTA and PHYLIP files.
    """
    aligned_seqs: Dict[str, Dict[int, str]] = {}  # genome -> {family_id -> aln_segment}
    aln_lengths: Dict[int, int] = {}

    for fid, aln_path in alignment_files.items():
        aln_seqs = _read_fasta(aln_path)
        if not aln_seqs:
            continue
        aln_lengths[fid] = len(list(aln_seqs.values())[0])

        for header, seq in aln_seqs.items():
            gid = header.split(':')[0].replace('rep:', '')
            if gid not in aligned_seqs:
                aligned_seqs[gid] = {}
            aligned_seqs[gid][fid] = seq

    # Handle empty alignment case
    if not aligned_seqs or not aln_lengths:
        print("[Step4] No aligned sequences to concatenate")
        return None

    # Write concatenated FASTA
    with open(concat_fa_path, 'w') as f:
        for gid, family_seqs in aligned_seqs.items():
            concat_seq = ''
            for fid in sorted(aln_lengths.keys()):
                concat_seq += family_seqs.get(fid, '-' * aln_lengths[fid])
            f.write(f">{gid}\n{concat_seq}\n")

    # Write PHYLIP (interleaved)
    genomes = sorted(aligned_seqs.keys())
    total_len = sum(aln_lengths.values())

    with open(concat_phy_path, 'w') as f:
        f.write(f"{len(genomes)} {total_len}\n")
        for gid in genomes:
            concat_seq = ''
            for fid in sorted(aln_lengths.keys()):
                concat_seq += aligned_seqs[gid].get(fid, '-' * aln_lengths[fid])
            f.write(f"{gid:10s} {concat_seq}\n")

    print(f"[Step4] Concatenated alignment: {len(genomes)} genomes x {total_len} positions")
    print(f"[Step4] Saved: {concat_fa_path}")
    print(f"[Step4] Saved: {concat_phy_path}")

    return concat_fa_path, concat_phy_path


def _read_fasta(path: str) -> Dict[str, str]:
    """Read FASTA into dict."""
    seqs = {}
    current_header = None
    current_seq = []
    with open(path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_header is not None:
                    seqs[current_header] = ''.join(current_seq)
                current_header = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_header is not None:
        seqs[current_header] = ''.join(current_seq)
    return seqs


# ---- Step 5: Build phylogeny ----

def step5_build_tree(
    concat_phy_path: str,
    output_dir: str,
    iqtree_path: str = 'iqtree',
    model: str = 'AUTO',
    threads: int = 4,
) -> str:
    """Build phylogeny with IQ-TREE."""
    print("\n" + "=" * 60)
    print("STEP 5: Building phylogeny (IQ-TREE)")
    print("=" * 60)

    # Auto-resolve iqtree
    iqtree_path = resolve_tool('iqtree', iqtree_path)

    if not os.path.exists(iqtree_path) and not shutil.which(iqtree_path):
        print(f"[Step5] Warning: IQ-TREE not found at '{iqtree_path}'")
        print("[Step5] Please install IQ-TREE or provide the correct path.")
        print("[Step5] Download: http://www.iqtree.org/")
        print("[Step5] Skipping tree building.")
        return ''

    tree_path = os.path.join(output_dir, 'step5_phylogeny.tree')

    cmd = [
        iqtree_path,
        '-s', concat_phy_path,
        '-m', model,
        '-nt', str(threads),
        '-bb', '1000',  # ultrafast bootstrap
        '-pre', os.path.join(output_dir, 'step5_iqtree'),
        '-quiet',
    ]

    try:
        run_cmd(cmd, timeout=7200)

        # Find the tree file
        for ext in ['.treefile', '_iqtree.treefile']:
            candidate = os.path.join(output_dir, 'step5_iqtree' + ext)
            if os.path.exists(candidate):
                shutil.move(candidate, tree_path)
                break

        if os.path.exists(tree_path):
            print(f"[Step5] Tree saved to: {tree_path}")
        else:
            print(f"[Step5] Warning: Tree file not found after IQ-TREE run")

    except Exception as e:
        print(f"[Step5] Warning: Tree building failed: {e}")
        print("[Step5] IQ-TREE may have encountered alignment issues.")
        print("[Step5] Try checking the alignment quality.")

    return tree_path


# ---- Report generation ----

def generate_report(output_dir: str, query_path: str, steps_taken: List[str]):
    """Generate a summary HTML report."""
    report_path = os.path.join(output_dir, 'report.html')

    query_name = Path(query_path).stem
    steps_data = {}

    for step in steps_taken:
        if step == 'step1':
            candidates_path = os.path.join(output_dir, 'step1_candidates.json')
            if os.path.exists(candidates_path):
                with open(candidates_path, 'r') as f:
                    data = json.load(f)
                    steps_data['step1'] = data.get('candidates', [])
        elif step == 'step3':
            families_path = os.path.join(output_dir, 'step3_core_proteins.json')
            if os.path.exists(families_path):
                with open(families_path, 'r') as f:
                    families = json.load(f)
                    steps_data['step3'] = {
                        'count': len(families),
                        'families': families[:10],
                    }
        elif step == 'step5':
            tree_path = os.path.join(output_dir, 'step5_phylogeny.tree')
            if os.path.exists(tree_path):
                with open(tree_path, 'r') as f:
                    tree_content = f.read()
                    steps_data['step5'] = {'tree': tree_content}

    html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>OrthoPath Report - {query_name}</title>
<style>
body {{ font-family: system-ui, sans-serif; max-width: 900px; margin: 2em auto; padding: 0 1em; background: #f8f9fa; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 0.3em; }}
h2 {{ color: #34495e; margin-top: 1.5em; }}
.step {{ background: white; border-radius: 8px; padding: 1em; margin: 1em 0; box-shadow: 0 1px 3px rgba(0,0,0,0.1); }}
.stat {{ display: inline-block; background: #3498db; color: white; border-radius: 4px; padding: 0.2em 0.6em; margin: 0.2em; }}
table {{ border-collapse: collapse; width: 100%; }}
th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
th {{ background: #3498db; color: white; }}
tr:nth-child(even) {{ background: #f2f2f2; }}
pre {{ background: #2c3e50; color: #ecf0f1; padding: 1em; border-radius: 4px; overflow-x: auto; }}
</style>
</head>
<body>
<h1>OrthoPath Phylogenomic Report</h1>
<div class="step">
<p><strong>Query genome:</strong> {query_name}</p>
<p><strong>Steps completed:</strong> {', '.join(steps_taken)}</p>
</div>
"""

    if 'step1' in steps_data:
        candidates = steps_data['step1']
        html += f"""
<div class="step">
<h2>Step 1: Nearest Reference Genomes</h2>
<p><span class="stat">{len(candidates)} candidates</span></p>
<table>
<tr><th>Rank</th><th>Reference</th><th>Score</th><th>Distance</th></tr>
"""
        for i, c in enumerate(candidates[:20]):
            html += f"<tr><td>{i+1}</td><td>{c.get('reference','')}</td>"
            html += f"<td>{c.get('score', 0.0):.4f}</td><td>{c.get('distance', 0.0):.4f}</td></tr>\n"
        html += "</table></div>\n"

    if 'step3' in steps_data:
        info = steps_data['step3']
        html += f"""
<div class="step">
<h2>Step 3: Core Protein Families</h2>
<p><span class="stat">{info['count']} families</span></p>
</div>\n"""

    if 'step5' in steps_data:
        info = steps_data['step5']
        html += f"""
<div class="step">
<h2>Step 5: Phylogenetic Tree</h2>
<pre>{info['tree'][:2000]}</pre>
</div>\n"""

    html += """
</body>
</html>
"""

    with open(report_path, 'w') as f:
        f.write(html)

    print(f"[OrthoPath] Report saved to: {report_path}")
    return report_path


# ---- Main pipeline ----

def main():
    parser = argparse.ArgumentParser(
        description=f'OrthoPath v{VERSION} - End-to-end phylogenomic pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage with OrthoPath database
  python scripts/orthopath.py --query genome.fna --db ref_db.bin --output results/

  # With custom parameters
  python scripts/orthopath.py --query genome.fna --db ref_db.bin --output results/ \\
      --nearest-n 50 --protein-k 7 --core-coverage 0.95 \\
      --mafft /path/to/mafft --iqtree /path/to/iqtree

Tools:
  OrthoPath classify: built-in (omegamash command)
  Protein extractor:   scripts/protein_extractor.py
  Protein clusterer:   protein-cluster (C++ binary)
  MAFFT:               External (https://mafft.cbrc.jp/alignment/software/)
  IQ-TREE:             External (http://www.iqtree.org/)
"""
    )

    # Input/Output
    parser.add_argument('--query', required=True, help='Query genome (FASTA, .fna)')
    parser.add_argument('--db', required=True, help='OrthoPath reference database (.bin)')
    parser.add_argument('--output', required=True, help='Output directory')

    # OrthoPath
    parser.add_argument('--nearest-n', type=int, default=30,
                        help='Number of nearest genomes to select (default: 30)')
    parser.add_argument('--omegamash', default='omegamash',
                        help='Path to OrthoPath executable (default: omegamash)')

    # Protein extraction
    parser.add_argument('--prodigal', default='prodigal',
                        help='Path to Prodigal executable (default: prodigal)')
    parser.add_argument('--skip-proteins', action='store_true',
                        help='Skip protein extraction (use pre-computed proteins)')

    # Protein clustering
    parser.add_argument('--protein-k', type=int, default=7,
                        help='Protein k-mer size (default: 7)')
    parser.add_argument('--similarity-threshold', type=float, default=0.3,
                        help='Min similarity for protein clustering (default: 0.3)')
    parser.add_argument('--core-coverage', type=float, default=0.90,
                        help='Min genome coverage for core proteins (default: 0.90)')

    # MSA & Tree
    parser.add_argument('--mafft', default='mafft',
                        help='Path to MAFFT executable (default: mafft)')
    parser.add_argument('--iqtree', default='iqtree',
                        help='Path to IQ-TREE executable (default: iqtree)')
    parser.add_argument('--threads', type=int, default=4,
                        help='Number of threads (default: 4)')

    # Pre-computed data
    parser.add_argument('--proteins-json',
                        help='Skip steps 1-3, use pre-computed proteins JSON')
    parser.add_argument('--core-proteins-json',
                        help='Skip step 3, use pre-computed core proteins JSON')

    # Pipeline control
    parser.add_argument('--stop-after', choices=['step1', 'step2', 'step3', 'step4'],
                        help='Stop after specified step (for debugging)')

    args = parser.parse_args()

    # Create output directory
    os.makedirs(args.output, exist_ok=True)

    print(f"OrthoPath v{VERSION}")
    print(f"Query: {args.query}")
    print(f"Database: {args.db}")
    print(f"Output: {args.output}")
    print()

    steps_taken = []

    # ---- Step 1: Find nearest genomes ----
    if args.proteins_json:
        print("[OrthoPath] Using pre-computed proteins, skipping steps 1-2...")
        candidate_genomes = []
    else:
        candidate_genomes = step1_find_nearest(
            args.query, args.db, args.output,
            top_n=args.nearest_n,
            omegamash_path=args.omegamash,
        )
        steps_taken.append('step1')

        if args.stop_after == 'step1':
            print("[OrthoPath] Stopping after step 1.")
            return

        # ---- Step 2: Extract proteins ----
        proteins_json = step2_extract_proteins(
            candidate_genomes, args.query, args.output,
            prodigal_path=args.prodigal,
            threads=args.threads,
        )
        steps_taken.append('step2')

        if args.stop_after == 'step2':
            print("[OrthoPath] Stopping after step 2.")
            return

    # ---- Step 3: Protein clustering ----
    if args.core_proteins_json:
        core_families_json = args.core_proteins_json
    elif args.proteins_json:
        core_families_json = step3_cluster_proteins(
            args.proteins_json, args.output,
            k=args.protein_k,
            similarity_threshold=args.similarity_threshold,
            min_coverage=args.core_coverage,
            threads=args.threads,
        )
        steps_taken.append('step3')
    else:
        proteins_json = os.path.join(args.output, 'step2_proteins.json')
        if not os.path.exists(proteins_json):
            print(f"[OrthoPath] Error: Proteins JSON not found: {proteins_json}")
            sys.exit(1)

        core_families_json = step3_cluster_proteins(
            proteins_json, args.output,
            k=args.protein_k,
            similarity_threshold=args.similarity_threshold,
            min_coverage=args.core_coverage,
            threads=args.threads,
        )
        steps_taken.append('step3')

    if args.stop_after == 'step3':
        print("[OrthoPath] Stopping after step 3.")
        return

    # ---- Step 4: MSA ----
    if args.proteins_json:
        proteins_json = args.proteins_json

    alignment_files = step4_msa(
        core_families_json, proteins_json, args.output,
        mafft_path=args.mafft,
        threads=args.threads,
    )
    steps_taken.append('step4')

    if args.stop_after == 'step4':
        print("[OrthoPath] Stopping after step 4.")
        return

    # ---- Step 5: Build tree ----
    concat_phy = os.path.join(args.output, 'step4_concat_alignment.phy')
    if os.path.exists(concat_phy):
        tree_path = step5_build_tree(
            concat_phy, args.output,
            iqtree_path=args.iqtree,
            threads=args.threads,
        )
        if tree_path:
            steps_taken.append('step5')

    # ---- Report ----
    generate_report(args.output, args.query, steps_taken)

    print("\n" + "=" * 60)
    print("OrthoPath pipeline complete!")
    print(f"Output directory: {args.output}")
    print("=" * 60)


if __name__ == '__main__':
    main()
