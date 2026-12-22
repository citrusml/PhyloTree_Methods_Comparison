#!/usr/bin/env python3
"""
Plot Core3 (PSA+NJ, MSA+NJ, MSA+ML) nRF vs Taxa count N across
NELSI autocorrelated rate variance nu in {0.0, 0.3, 0.6} and
evolutionary distances D in {0.5, 1.0, 1.5} in a single 3x3 figure.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from plot_graph_benchmark import (  # noqa: E402
    CORE3_PIPELINES,
    SLIDE_CORE3_STYLES,
    SLIDE_LABELS,
    _aggregate_by_x,
    _setup_style,
)

CONDITION_MAP: Dict[Tuple[float, int], str] = {
    (0.0, 8): "nelsi_N8_L500_v00_lba1",
    (0.0, 16): "nelsi_N16_L500_v00_lba1",
    (0.0, 32): "nelsi_N32_L500_v00_lba1",
    (0.0, 64): "nelsi_N64_L500_v00_lba1",
    (0.0, 128): "nelsi_N128_L500_v00_lba1",
    (0.3, 8): "nelsi_N8_L500_v03_lba1",
    (0.3, 16): "nelsi_N16_L500_v03_lba1",
    (0.3, 32): "nelsi_N32_L500_v03_lba1",
    (0.3, 64): "nelsi_N64_L500_v03_lba1",
    (0.3, 128): "nelsi_N128_L500_v03_lba1",
    (0.6, 8): "taxa_N8_L500_v06_lba1",
    (0.6, 16): "taxa_N16_L500_v06_lba1",
    (0.6, 32): "default_N32_L500_v06_lba1",
    (0.6, 64): "taxa_N64_L500_v06_lba1",
    (0.6, 128): "taxa_N128_L500_v06_lba1",
}

NU_VALUES: List[float] = [0.0, 0.3, 0.6]
DISTANCES: List[float] = [0.5, 1.0, 1.5]
TAXA_TICKS: List[int] = [8, 16, 32, 64, 128]


def load_combined_core3(results_dir: Path) -> pd.DataFrame:
    """
    Load and combine Core3 rows across (nu, N) condition directories.

    Parameters
    ----------
    results_dir : Path
        Path to `results/graph_benchmark`.

    Returns
    -------
    pd.DataFrame
        Combined DataFrame with `nelsi_v` and `num_taxa` columns.
    """
    frames: List[pd.DataFrame] = []
    for (nu, n_taxa), dirname in sorted(CONDITION_MAP.items()):
        csv_path = results_dir / dirname / "benchmark_summary.csv"
        if not csv_path.is_file():
            continue
        df = pd.read_csv(csv_path, usecols=["distance", "pipeline", "nrf_distance"])
        df = df[df["distance"].isin(DISTANCES) & df["pipeline"].isin(CORE3_PIPELINES)].copy()
        df["nelsi_v"] = nu
        df["num_taxa"] = n_taxa
        frames.append(df)
    if not frames:
        raise FileNotFoundError(f"No matching benchmark_summary.csv found in {results_dir}")
    return pd.concat(frames, ignore_index=True)


def plot_core3_grid(df: pd.DataFrame, out_path: Path, slide: bool = False) -> None:
    """
    Plot a 3x3 grid of Core3 nRF vs Taxa count N (rows=D, cols=nu).

    Parameters
    ----------
    df : pd.DataFrame
        Combined benchmark DataFrame from `load_combined_core3`.
    out_path : Path
        Output PNG file path.
    slide : bool, optional
        Use slide-friendly typography if True.

    Returns
    -------
    None
    """
    _setup_style(slide=slide)
    fig, axes = plt.subplots(
        len(DISTANCES),
        len(NU_VALUES),
        figsize=(13.2, 10.2),
        dpi=300,
        sharex=True,
        sharey=True,
    )

    nu_titles = {
        0.0: r"$\nu = 0.0$ (Strict Clock)",
        0.3: r"$\nu = 0.3$",
        0.6: r"$\nu = 0.6$",
    }

    for r_idx, dist in enumerate(DISTANCES):
        for c_idx, nu in enumerate(NU_VALUES):
            ax = axes[r_idx, c_idx]
            sub = df[(df["distance"] == dist) & (df["nelsi_v"] == nu)]
            for pipe in CORE3_PIPELINES:
                agg = _aggregate_by_x(sub, "num_taxa", [pipe])
                if agg.empty:
                    continue
                color, marker, ls = SLIDE_CORE3_STYLES[pipe]
                ax.errorbar(
                    agg["num_taxa"],
                    agg["mean"],
                    yerr=agg["se"],
                    label=SLIDE_LABELS[pipe] if (r_idx == 0 and c_idx == 0) else None,
                    color=color,
                    marker=marker,
                    linestyle=ls,
                    linewidth=2.3,
                    markersize=6.0,
                    capsize=3.0,
                    elinewidth=1.2,
                )

            ax.set_xscale("log", base=2)
            ax.set_xticks(TAXA_TICKS)
            ax.set_xticklabels([str(x) for x in TAXA_TICKS])
            ax.set_xlim(6.8, 150)
            ax.set_ylim(0.0, 0.25)

            if r_idx == 0:
                ax.set_title(nu_titles[nu], pad=10, fontweight="bold")
            if c_idx == 0:
                ax.set_ylabel(f"D = {dist}\nnRF Distance")
            if r_idx == len(DISTANCES) - 1:
                ax.set_xlabel("Number of Taxa ($N$)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.965),
        ncol=3,
        frameon=True,
        framealpha=0.95,
        edgecolor="#CCCCCC",
        fontsize=11.5 if not slide else 15.0,
    )
    fig.suptitle(
        r"Core3 Taxa Scaling Across $\nu \in \{0.0, 0.3, 0.6\}$ and $D \in \{0.5, 1.0, 1.5\}$ ($L=500$, LBA=1x)",
        y=0.995,
        fontsize=13.5 if not slide else 17.0,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.925])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """
    CLI entry point for generating the unified Core3 (nu x N x D) plot.

    Returns
    -------
    None
    """
    parser = argparse.ArgumentParser(description="Plot Core3 taxa scaling for nu=0.0, 0.3, 0.6.")
    parser.add_argument("--results_dir", default="results/graph_benchmark")
    parser.add_argument("--out", default="graph/plots/nelsi_v00_03_06_taxa_core3.png")
    parser.add_argument("--slide", action="store_true")
    args = parser.parse_args()

    df = load_combined_core3(Path(args.results_dir))
    out_path = Path(args.out)
    plot_core3_grid(df, out_path, slide=args.slide)
    print(f"Saved: {out_path}")

    piv = df.pivot_table(
        index=["distance", "nelsi_v", "pipeline"],
        columns="num_taxa",
        values="nrf_distance",
        aggfunc="mean",
    )
    print("\n=== Mean nRF (Core3 across nu=0.0, 0.3, 0.6) ===")
    print(piv.round(4).to_string())


if __name__ == "__main__":
    main()
