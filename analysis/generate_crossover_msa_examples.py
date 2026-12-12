#!/usr/bin/env python3
"""
Generate concrete MSA examples around the PSA+NJ (MMSEQS+NJ linear) vs MSA+ML
crossover point in `results_nelsi_taxa32_L500` (D = 1.5 and D = 2.0, sss ~ 0.04-0.06).

Outputs are saved under:
  results/results_nelsi_taxa32_L500/crossover_msa_examples/
    - D{dist}_L500_rep{rep}/
        - true_tree.nwk
        - seqs.fasta
        - true_msa.fasta
        - msa.fasta
        - mmseqs_nj.nwk
        - msa_ml.nwk
    - crossover_examples_summary.csv
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, List

import dendropy
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))


def _compute_nrf(true_nwk: Path, est_nwk: Path) -> float:
    """
    Compute normalized unrooted Robinson-Foulds distance between two Newick files.

    Parameters
    ----------
    true_nwk : Path
        Ground-truth Newick tree path.
    est_nwk : Path
        Estimated Newick tree path.

    Returns
    -------
    float
        Normalized Robinson-Foulds distance in [0, 1] [unitless].
    """
    tns = dendropy.TaxonNamespace()
    t_true = dendropy.Tree.get(
        path=str(true_nwk), schema="newick", taxon_namespace=tns, preserve_underscores=True
    )
    t_est = dendropy.Tree.get(
        path=str(est_nwk), schema="newick", taxon_namespace=tns, preserve_underscores=True
    )
    t_true.is_rooted = False
    t_est.is_rooted = False
    t_true.deroot()
    t_est.deroot()
    t_true.encode_bipartitions()
    t_est.encode_bipartitions()
    rf = float(dendropy.calculate.treecompare.symmetric_difference(t_true, t_est))
    n_taxa = len(tns)
    max_rf = float(2 * (n_taxa - 3)) if n_taxa > 3 else 1.0
    return rf / max_rf


def _run(cmd: List[str], env: Dict[str, str]) -> None:
    """
    Run a subprocess command and raise on non-zero exit.

    Parameters
    ----------
    cmd : List[str]
        Command and arguments.
    env : Dict[str, str]
        Environment variables.
    """
    subprocess.run(cmd, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def generate_examples(
    outdir: Path,
    distances: List[float],
    replicates: int = 5,
    taxa: int = 32,
    length: int = 500,
    nelsi_v: float = 0.3,
    threads: int = 2,
    base_seed: int = 32000,
) -> pd.DataFrame:
    """
    Simulate NELSI trees, sequences with indels, MAFFT MSAs, MMSEQS+NJ trees,
    and MSA+ML trees around the SSS crossover region.

    Parameters
    ----------
    outdir : Path
        Output directory for example alignments and summary CSV.
    distances : List[float]
        Evolutionary distances to simulate [substitutions/site].
    replicates : int, optional
        Number of replicates per distance (unitless). Default is 5.
    taxa : int, optional
        Number of terminal taxa (unitless). Default is 32.
    length : int, optional
        Root sequence length [sites]. Default is 500.
    nelsi_v : float, optional
        NELSI Kishino autocorrelation parameter v (unitless). Default is 0.3.
    threads : int, optional
        Threads per tool invocation (unitless). Default is 2.
    base_seed : int, optional
        Base RNG seed (unitless). Default is 32000.

    Returns
    -------
    pd.DataFrame
        Per-replicate summary of SSS, alignment accuracy, and tree nRF.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    py_exe = sys.executable
    py_bin = str(Path(py_exe).resolve().parent)
    env = os.environ.copy()
    env["PATH"] = f"{py_bin}{os.pathsep}{env.get('PATH', '')}"

    iqtree_bin = shutil.which("iqtree", path=env["PATH"]) or shutil.which("iqtree2", path=env["PATH"])
    rscript_bin = shutil.which("Rscript", path=env["PATH"])
    mafft_bin = shutil.which("mafft", path=env["PATH"])
    if not iqtree_bin or not rscript_bin or not mafft_bin:
        raise RuntimeError(
            f"Missing required tools: iqtree={iqtree_bin}, Rscript={rscript_bin}, mafft={mafft_bin}"
        )

    rows: List[Dict[str, object]] = []
    seed_counter = base_seed

    for dist in distances:
        for rep in range(1, replicates + 1):
            seed_counter += 1
            rep_dir = outdir / f"D{dist}_L{length}_rep{rep}"
            rep_dir.mkdir(parents=True, exist_ok=True)

            true_tree = rep_dir / "true_tree.nwk"
            seqs_fasta = rep_dir / "seqs.fasta"
            true_msa = rep_dir / "true_msa.fasta"
            est_msa = rep_dir / "msa.fasta"
            mmseqs_tree = rep_dir / "mmseqs_nj.nwk"
            mmseqs_mat = rep_dir / "mmseqs_matrix.phylip"
            msa_ml_tree = rep_dir / "msa_ml.nwk"

            # 1. NELSI tree
            _run(
                [
                    rscript_bin,
                    str(_REPO_ROOT / "bin" / "generate_tree_nelsi.R"),
                    "--taxa", str(taxa),
                    "--scale", str(dist),
                    "--seed", str(seed_counter),
                    "--model", "nelsi_kishino",
                    "--v", str(nelsi_v),
                    "--initial_rate", "1.0",
                    "--scale_mode", "root_to_tip",
                    "--outtree", str(true_tree),
                ],
                env=env,
            )

            # 2. AliSim WAG+G4 + Zipfian indels
            sim_prefix = rep_dir / "sim_tmp"
            _run(
                [
                    iqtree_bin,
                    "--alisim", str(sim_prefix),
                    "-m", "WAG+G4{1.0}",
                    "--length", str(length),
                    "-t", str(true_tree),
                    "--indel", "0.10,0.10",
                    "--indel-size", "POW{1.7/50},POW{1.7/50}",
                    "-af", "fasta",
                    "-seed", str(seed_counter),
                    "--redo",
                ],
                env=env,
            )
            shutil.move(str(sim_prefix) + ".unaligned.fa", seqs_fasta)
            shutil.move(str(sim_prefix) + ".fa", true_msa)
            for leftover in rep_dir.glob("sim_tmp*"):
                leftover.unlink()

            # 3. MAFFT MSA
            mafft_res = subprocess.run(
                [mafft_bin, "--auto", "--quiet", "--thread", str(threads), str(seqs_fasta)],
                env=env,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            est_msa.write_text(mafft_res.stdout, encoding="utf-8")

            # 4. MMSEQS+NJ (SSS linear)
            _run(
                [
                    py_exe,
                    str(_REPO_ROOT / "bin" / "run_mmseqs_nj.py"),
                    "--fasta", str(seqs_fasta),
                    "--dist_model", "linear",
                    "--outtree", str(mmseqs_tree),
                    "--outmatrix", str(mmseqs_mat),
                    "--threads", str(threads),
                ],
                env=env,
            )

            # 5. MSA+ML (WAG+G4)
            _run(
                [
                    py_exe,
                    str(_REPO_ROOT / "bin" / "run_msa_ml.py"),
                    "--msa", str(est_msa),
                    "--outtree", str(msa_ml_tree),
                    "--model", "WAG+G4",
                    "--threads", str(threads),
                ],
                env=env,
            )

            # 6. SSS & Alignment metrics
            sss_csv = rep_dir / "sss_tmp.csv"
            aln_csv = rep_dir / "aln_tmp.csv"
            _run(
                [
                    py_exe,
                    str(_REPO_ROOT / "bin" / "calculate_sss.py"),
                    "--fasta", str(seqs_fasta),
                    "--distance", str(dist),
                    "--length", str(length),
                    "--threads", str(threads),
                    "--outcsv", str(sss_csv),
                ],
                env=env,
            )
            _run(
                [
                    py_exe,
                    str(_REPO_ROOT / "bin" / "calculate_alignment_metrics.py"),
                    "--truemsa", str(true_msa),
                    "--estmsa", str(est_msa),
                    "--distance", str(dist),
                    "--length", str(length),
                    "--replicate", str(rep),
                    "--outcsv", str(aln_csv),
                ],
                env=env,
            )

            sss_df = pd.read_csv(sss_csv)
            aln_df = pd.read_csv(aln_csv)
            sss_csv.unlink()
            aln_csv.unlink()

            nrf_mmseqs = _compute_nrf(true_tree, mmseqs_tree)
            nrf_ml = _compute_nrf(true_tree, msa_ml_tree)

            rows.append(
                {
                    "dir": rep_dir.name,
                    "distance": dist,
                    "length": length,
                    "replicate": rep,
                    "sss_mean": float(sss_df["sss_mean"].iloc[0]),
                    "sp_score": float(aln_df["sp_score"].iloc[0]),
                    "modeler_score": float(aln_df["modeler_score"].iloc[0]),
                    "true_msa_length": int(aln_df["true_msa_length"].iloc[0]),
                    "est_msa_length": int(aln_df["est_msa_length"].iloc[0]),
                    "msa_length_ratio": float(aln_df["msa_length_ratio"].iloc[0]),
                    "est_gap_ratio": float(aln_df["est_gap_ratio"].iloc[0]),
                    "mmseqs_nj_nrf": nrf_mmseqs,
                    "msa_ml_nrf": nrf_ml,
                    "ml_minus_nj_nrf": nrf_ml - nrf_mmseqs,
                }
            )
            print(
                f"[{rep_dir.name}] sss={rows[-1]['sss_mean']:.4f} "
                f"SP={rows[-1]['sp_score']:.4f} "
                f"MMSEQS+NJ={nrf_mmseqs:.4f} vs MSA+ML={nrf_ml:.4f}"
            )

    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(outdir / "crossover_examples_summary.csv", index=False)
    return summary_df


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate crossover MSA examples for nelsi_taxa32_L500.")
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("results/results_nelsi_taxa32_L500/crossover_msa_examples"),
    )
    parser.add_argument("--distances", nargs="+", type=float, default=[1.5, 2.0])
    parser.add_argument("--replicates", type=int, default=5)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    df = generate_examples(
        outdir=args.outdir,
        distances=args.distances,
        replicates=args.replicates,
        threads=args.threads,
    )
    print("\nSummary written to:", args.outdir / "crossover_examples_summary.csv")
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
