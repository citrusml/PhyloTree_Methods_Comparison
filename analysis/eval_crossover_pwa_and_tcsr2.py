#!/usr/bin/env python3
"""
Run Poisson Needleman-Wunsch + NJ (`gap_open=20.0`, `gap_extend=2.0`) on the 10
crossover MSA examples in `results/results_nelsi_taxa32_L500/crossover_msa_examples/`
and compute `TCSr2` and `nRF` for `MSA+ML`, `PSA+NJ (Poisson NW)`, and
`MMSEQS+NJ (SSS linear)`.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import os
from pathlib import Path
import subprocess
import sys
from typing import Dict, List, Set

import dendropy
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parent.parent
_REALDATA_ROOT = Path("/Users/aibarakazuki/RealData_Comparison")
for p in (_REPO_ROOT, _REALDATA_ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from src.tcsr_calculator import compute_tree_tcsr  # noqa: E402


def _build_true_tree_clade_map(true_nwk_path: Path) -> tuple[Dict[str, Set[str]], int]:
    """
    Extract all non-trivial rooted clades (`1 < |clade| < N`) from `true_tree.nwk`
    as a `taxa_map` compatible with `compute_tree_tcsr(..., species_code_len=99)`.

    Parameters
    ----------
    true_nwk_path : Path
        Path to rooted ground-truth Newick tree (`true_tree.nwk`).

    Returns
    -------
    Tuple[Dict[str, Set[str]], int]
        `(taxa_map, max_penalty)` where `max_penalty = sum(|L_c| - 1)`.
    """
    t = dendropy.Tree.get(path=str(true_nwk_path), schema="newick", preserve_underscores=True)
    all_leaves = [leaf.taxon.label for leaf in t.leaf_node_iter()]
    n_total = len(all_leaves)
    taxa_map: Dict[str, Set[str]] = {name: set() for name in all_leaves}

    max_pen = 0
    clade_idx = 0
    for node in t.preorder_node_iter():
        if node.is_leaf():
            continue
        clade_leaves = [leaf.taxon.label for leaf in node.leaf_iter()]
        if 1 < len(clade_leaves) < n_total:
            clade_idx += 1
            cname = f"C{clade_idx}"
            for name in clade_leaves:
                taxa_map[name].add(cname)
            max_pen += len(clade_leaves) - 1

    return taxa_map, max_pen


def compute_tcsr2_against_true_tree(
    est_nwk_path: Path,
    taxa_map: Dict[str, Set[str]],
    max_pen: int,
) -> float:
    """
    Compute `TCSr2 = 1 - raw_tcsr / max_penalty` of an estimated tree against
    the reference clades of `true_tree.nwk`.

    Parameters
    ----------
    est_nwk_path : Path
        Path to estimated Newick tree.
    taxa_map : Dict[str, Set[str]]
        Reference clade mapping per taxon (unitless).
    max_pen : int
        Maximum possible TCSr penalty across evaluated clades (unitless).

    Returns
    -------
    float
        TCSr2 score in (-inf, 1.0], where 1.0 is perfect congruence [unitless].
    """
    nwk_str = est_nwk_path.read_text(encoding="utf-8").strip()
    raw_score, _, _ = compute_tree_tcsr(nwk_str, taxa_map, species_code_len=99)
    if np.isnan(raw_score) or max_pen <= 0:
        return float("nan")
    return float(1.0 - raw_score / float(max_pen))


def _compute_nrf(true_nwk: Path, est_nwk: Path) -> float:
    """Compute normalized unrooted Robinson-Foulds distance [unitless]."""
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Poisson NW+NJ and compute TCSr2.")
    parser.add_argument(
        "--examples_dir",
        type=Path,
        default=Path("results/results_nelsi_taxa32_L500/crossover_msa_examples"),
    )
    parser.add_argument("--gap_open", type=float, default=10.0)
    parser.add_argument("--gap_extend", type=float, default=1.0)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    summary_in = pd.read_csv(args.examples_dir / "crossover_examples_summary.csv")
    py_exe = sys.executable
    py_bin = str(Path(py_exe).resolve().parent)
    env = os.environ.copy()
    env["PATH"] = f"{py_bin}{os.pathsep}{env.get('PATH', '')}"

    records: List[Dict[str, object]] = []
    for _, row in summary_in.iterrows():
        rep_dir = args.examples_dir / str(row["dir"])
        seqs_fasta = rep_dir / "seqs.fasta"
        true_tree = rep_dir / "true_tree.nwk"
        msa_ml_tree = rep_dir / "msa_ml.nwk"
        mmseqs_tree = rep_dir / "mmseqs_nj.nwk"
        pwa_tree = rep_dir / "pwa_nj.nwk"
        pwa_mat = rep_dir / "pwa_matrix.phylip"

        subprocess.run(
            [
                py_exe,
                str(_REPO_ROOT / "bin" / "run_pwa_nj.py"),
                "--fasta", str(seqs_fasta),
                "--dist_model", "poisson",
                "--gap_open", str(args.gap_open),
                "--gap_extend", str(args.gap_extend),
                "--tool", "rapidnj",
                "--threads", str(args.threads),
                "--outtree", str(pwa_tree),
                "--outmatrix", str(pwa_mat),
            ],
            env=env,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        taxa_map, max_pen = _build_true_tree_clade_map(true_tree)
        tcsr2_true = compute_tcsr2_against_true_tree(true_tree, taxa_map, max_pen)
        tcsr2_ml = compute_tcsr2_against_true_tree(msa_ml_tree, taxa_map, max_pen)
        tcsr2_pwa = compute_tcsr2_against_true_tree(pwa_tree, taxa_map, max_pen)
        tcsr2_mmseqs = compute_tcsr2_against_true_tree(mmseqs_tree, taxa_map, max_pen)
        nrf_pwa = _compute_nrf(true_tree, pwa_tree)

        rec = dict(row)
        rec.update(
            {
                "true_tcsr2_check": tcsr2_true,
                "pwa_nj_nrf": nrf_pwa,
                "msa_ml_tcsr2": tcsr2_ml,
                "pwa_nj_tcsr2": tcsr2_pwa,
                "mmseqs_nj_tcsr2": tcsr2_mmseqs,
                "tcsr2_pwa_minus_ml": tcsr2_pwa - tcsr2_ml,
                "tcsr2_mmseqs_minus_ml": tcsr2_mmseqs - tcsr2_ml,
            }
        )
        records.append(rec)

    out_df = pd.DataFrame(records)
    out_csv = args.examples_dir / "crossover_examples_tcsr2_summary.csv"
    out_df.to_csv(out_csv, index=False)

    cols = [
        "dir",
        "sss_mean",
        "sp_score",
        "msa_ml_nrf",
        "pwa_nj_nrf",
        "mmseqs_nj_nrf",
        "msa_ml_tcsr2",
        "pwa_nj_tcsr2",
        "mmseqs_nj_tcsr2",
    ]
    print("Saved:", out_csv)
    print(out_df[cols].round(4).to_string(index=False))
    print("\nMean across 10 examples:")
    print(out_df[cols[1:]].mean().round(4).to_string())


if __name__ == "__main__":
    main()
