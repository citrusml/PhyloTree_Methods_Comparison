#!/usr/bin/env python3
"""
Plot ICS Full (v=0.3) vs WAG+G4 (v=0.3) nRF error-bar comparisons and
MSA+ML (ModelFinder BIC) selected model distributions.

Outputs (saved under `results/results_nelsi_ics_full_v03/`):
  1. `ics_vs_wag_nrf_errorbar.png`:
     2x2 error-bar comparison (Mean +/- SE) of nRF between ICS Full
     (`results_nelsi_ics_full_v03`, L=500, rep=20) and WAG+G4
     (`results_nelsi_yule`, L=500, rep=100) across shared methods:
       - MSA+ML (with ICS Full fixed WAG+G4 overlaid)
       - GS (Graph Splitting)
       - NJ (SSS linear)
       - NJ (SSS log)
  2. `ics_msa_ml_selected_models.png`:
     2-panel summary of `best_model_bic` selected by IQ-TREE ModelFinder
     under ICS Full (`results_nelsi_ics_full_v03`, n=100 replicates).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _aggregate_nrf(
    df: pd.DataFrame,
    pipeline_name: str,
    distances: List[float],
    length: int = 500,
) -> pd.DataFrame:
    """
    Compute mean, SD, SE, and count of nRF per evolutionary distance.

    Parameters
    ----------
    df : pd.DataFrame
        Benchmark summary dataframe containing `pipeline`, `distance`,
        `length`, and `nrf_distance` [unitless].
    pipeline_name : str
        Pipeline identifier in `df["pipeline"]` (unitless).
    distances : List[float]
        Evolutionary distances to include [substitutions/site].
    length : int, optional
        Sequence length filter [sites]. Default is 500.

    Returns
    -------
    pd.DataFrame
        Aggregated dataframe with columns `distance`, `mean`, `std`, `count`, `se`.
    """
    sub = df[
        (df["pipeline"] == pipeline_name)
        & (df["length"] == length)
        & (df["distance"].isin(distances))
    ].copy()
    agg = (
        sub.groupby("distance")["nrf_distance"]
        .agg(["mean", "std", "count"])
        .reset_index()
        .sort_values("distance")
    )
    agg["se"] = agg["std"] / np.sqrt(agg["count"].clip(lower=1))
    return agg


def plot_ics_vs_wag_nrf(
    ics_df: pd.DataFrame,
    wag_df: pd.DataFrame,
    out_path: Path,
    panels: Optional[List[Tuple[str, str, str]]] = None,
    shared_dists: Optional[List[float]] = None,
    ics_dists: Optional[List[float]] = None,
    wag_label: str = "WAG+G4 (nelsi_yule, rep=100)",
    ics_label: str = "ICS Full (v=0.3, rep=20)",
    suptitle: str = "ICS Full vs WAG+G4: Topological Error (nRF) across Methods (NELSI v=0.3, taxa=20, L=500)",
) -> None:
    """
    Plot 2x2 nRF error-bar comparison between ICS Full and WAG+G4.

    Parameters
    ----------
    ics_df : pd.DataFrame
        ICS Full benchmark summary.
    wag_df : pd.DataFrame
        WAG+G4 benchmark summary (`L=500`).
    out_path : Path
        Destination PNG file path.
    panels : Optional[List[Tuple[str, str, str]]], optional
        List of `(panel_title, ics_pipeline, wag_pipeline)` tuples.
    shared_dists : Optional[List[float]], optional
        Evolutionary distances for the WAG+G4 dataset [substitutions/site].
    ics_dists : Optional[List[float]], optional
        Evolutionary distances for the ICS Full dataset [substitutions/site].
    wag_label : str, optional
        Legend label for WAG+G4 (unitless).
    ics_label : str, optional
        Legend label for ICS Full (unitless).
    suptitle : str, optional
        Figure suptitle (unitless).
    """
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "legend.fontsize": 9.5,
        }
    )

    if shared_dists is None:
        shared_dists = [0.1, 0.5, 1.0, 2.0]
    if ics_dists is None:
        ics_dists = [0.1, 0.5, 1.0, 2.0, 3.0]
    if panels is None:
        panels = [
            ("MSA+ML (ModelFinder MFP)", "MSA+ML", "MSA+ML"),
            ("Graph Splitting (GS)", "GS", "GS"),
            ("NJ (SSS linear)", "MMSEQS+NJ", "PWA+NJ"),
            ("NJ (SSS log)", "MMSEQS+NJ_LOG", "MMSEQS+NJ"),
        ]

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5), sharex=True, sharey=True)
    axes_flat = axes.flatten()

    has_ics_wag = "MSA+ML_WAG_G4" in set(ics_df["pipeline"].unique())

    for ax, (title, ics_pipe, wag_pipe) in zip(axes_flat, panels):
        agg_ics = _aggregate_nrf(ics_df, ics_pipe, ics_dists, length=500)
        agg_wag = _aggregate_nrf(wag_df, wag_pipe, shared_dists, length=500)

        ax.errorbar(
            agg_wag["distance"],
            agg_wag["mean"],
            yerr=agg_wag["se"],
            marker="o",
            linestyle="-",
            linewidth=2.0,
            capsize=4,
            color="#1f77b4",
            label=wag_label,
        )
        ax.errorbar(
            agg_ics["distance"],
            agg_ics["mean"],
            yerr=agg_ics["se"],
            marker="s",
            linestyle="-",
            linewidth=2.0,
            capsize=4,
            color="#d62728",
            label=ics_label,
        )

        if ics_pipe == "MSA+ML" and has_ics_wag:
            agg_ics_wag = _aggregate_nrf(
                ics_df, "MSA+ML_WAG_G4", ics_dists, length=500
            )
            ax.errorbar(
                agg_ics_wag["distance"],
                agg_ics_wag["mean"],
                yerr=agg_ics_wag["se"],
                marker="^",
                linestyle="--",
                linewidth=1.8,
                capsize=4,
                color="#ff7f0e",
                label="ICS Full -> Fixed WAG+G4 (rep=20)",
            )

        ax.set_title(title, fontweight="bold")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xticks(ics_dists)
        ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    fig.supxlabel("Evolutionary Distance D (expected root-to-tip substitutions/site)", fontsize=12, fontweight="bold")
    fig.supylabel("Normalized Robinson-Foulds Distance (nRF, Mean ± SE)", fontsize=12, fontweight="bold")
    fig.suptitle(suptitle, fontsize=14, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.02, 0.03, 1.0, 0.95])
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_selected_models(
    ics_df: pd.DataFrame,
    out_path: Path,
    length: int = 500,
    suptitle: str = "Models Selected by MSA+ML (IQ-TREE MFP) under ICS Full (NELSI v=0.3, L=500, rep=20 x 5 distances)",
) -> None:
    """
    Plot MSA+ML (ModelFinder BIC) selected models under ICS Full.

    Parameters
    ----------
    ics_df : pd.DataFrame
        ICS Full benchmark summary.
    out_path : Path
        Destination PNG file path.
    length : int, optional
        Sequence length filter [sites]. Default is 500.
    suptitle : str, optional
        Figure suptitle (unitless).
    """
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "legend.fontsize": 9.5,
        }
    )

    ml_df = ics_df[(ics_df["pipeline"] == "MSA+ML") & (ics_df["length"] == length)].copy()
    ml_df["best_model_bic"] = ml_df["best_model_bic"].fillna("Unknown").astype(str)
    ml_df["base_matrix"] = ml_df["best_model_bic"].apply(lambda s: s.split("+")[0])

    counts = ml_df["best_model_bic"].value_counts().sort_values(ascending=True)
    total = len(ml_df)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8))

    # Left panel: exact model frequencies
    colors_left = [
        "#2ca02c" if m.startswith("LG") else "#ff7f0e" if m.startswith("Q.INSECT") else "#9467bd"
        for m in counts.index
    ]
    bars = ax1.barh(counts.index, counts.values, color=colors_left, edgecolor="black", alpha=0.88)
    for bar, val in zip(bars, counts.values):
        pct = 100.0 * float(val) / float(max(total, 1))
        ax1.text(
            val + max(total * 0.008, 0.5),
            bar.get_y() + bar.get_height() / 2.0,
            f"{val} ({pct:.1f}%)" if total > 100 else f"{val} ({pct:.0f}%)",
            va="center",
            fontsize=9.5,
        )
    ax1.set_xlim(0, max(counts.values) * 1.25)
    ax1.set_xlabel(f"Count of Replicates (out of {total})")
    ax1.set_title("Exact Model Selected by ModelFinder (BIC)", fontweight="bold")
    ax1.grid(axis="x", linestyle="--", alpha=0.4)

    # Right panel: stacked bar by evolutionary distance & base substitution matrix
    ct = pd.crosstab(ml_df["distance"], ml_df["base_matrix"])
    ct_pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
    matrix_order = [m for m in ["LG", "Q.INSECT", "Q.PLANT"] if m in ct_pct.columns]
    for m in ct_pct.columns:
        if m not in matrix_order:
            matrix_order.append(m)
    ct_pct = ct_pct[matrix_order]

    matrix_colors: Dict[str, str] = {
        "LG": "#2ca02c",
        "Q.INSECT": "#ff7f0e",
        "Q.PLANT": "#9467bd",
    }
    bottom = np.zeros(len(ct_pct), dtype=np.float64)
    x_labels = [f"D={d}" for d in ct_pct.index]
    x_pos = np.arange(len(ct_pct))

    for mat in ct_pct.columns:
        vals = ct_pct[mat].to_numpy(dtype=np.float64)
        ax2.bar(
            x_pos,
            vals,
            bottom=bottom,
            width=0.6,
            color=matrix_colors.get(mat, "#7f7f7f"),
            edgecolor="black",
            label=mat,
            alpha=0.88,
        )
        for xi, v, b in zip(x_pos, vals, bottom):
            if v >= 8.0:
                ax2.text(xi, b + v / 2.0, f"{v:.0f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=9.5)
        bottom += vals

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(x_labels)
    ax2.set_ylim(0, 105)
    ax2.set_ylabel("Percentage of Replicates (%)")
    ax2.set_xlabel("Evolutionary Distance D (substitutions/site)")
    ax2.set_title("Base Substitution Matrix by Distance (WAG selected: 0%)", fontweight="bold")
    ax2.legend(title="Base Matrix", loc="upper right", frameon=True)
    ax2.grid(axis="y", linestyle="--", alpha=0.4)

    fig.suptitle(suptitle, fontsize=13.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot ICS Full vs WAG+G4 nRF and selected ML models.")
    parser.add_argument(
        "--preset",
        choices=["nelsi_v03", "previous"],
        default="nelsi_v03",
        help="Preset comparison (`nelsi_v03` or `previous` paper_yule results_ics_full vs results_paper_tree3)",
    )
    parser.add_argument("--ics_csv", type=Path, default=None)
    parser.add_argument("--wag_csv", type=Path, default=None)
    parser.add_argument("--outdir", type=Path, default=None)
    args = parser.parse_args()

    if args.preset == "previous":
        ics_csv = args.ics_csv or Path("results/results_ics_full/benchmark_summary.csv")
        wag_csv = args.wag_csv or Path("results/results_paper_tree3/benchmark_summary.csv")
        outdir = args.outdir or Path("results/results_ics_full")
        panels: List[Tuple[str, str, str]] = [
            ("MSA+ML (ModelFinder MFP)", "MSA+ML", "MSA+ML"),
            ("Graph Splitting (GS)", "GS", "GS"),
            ("PWA+NJ (Poisson)", "PWA+NJ", "PWA+NJ"),
            ("MSA+NJ", "MSA+NJ", "MSA+NJ"),
        ]
        shared_dists = [0.1, 0.2, 0.5, 1.0, 1.5, 2.0]
        ics_dists = [0.1, 0.2, 0.5, 1.0, 1.5, 2.0]
        wag_label = "WAG+G4 (paper_tree3, taxa=20, rep=100)"
        ics_label = "ICS Full (paper_yule, taxa=32, rep=50)"
        nrf_suptitle = "Previous ICS Full vs WAG+G4: Topological Error (nRF) (paper_yule, L=500)"
        model_suptitle = "Models Selected by MSA+ML (IQ-TREE MFP) under Previous ICS Full (paper_yule, taxa=32, L=500, n=300)"
    else:
        ics_csv = args.ics_csv or Path("results/results_nelsi_ics_full_v03/benchmark_summary.csv")
        wag_csv = args.wag_csv or Path("results/results_nelsi_yule/benchmark_summary.csv")
        outdir = args.outdir or Path("results/results_nelsi_ics_full_v03")
        panels = [
            ("MSA+ML (ModelFinder MFP)", "MSA+ML", "MSA+ML"),
            ("Graph Splitting (GS)", "GS", "GS"),
            ("NJ (SSS linear)", "MMSEQS+NJ", "PWA+NJ"),
            ("NJ (SSS log)", "MMSEQS+NJ_LOG", "MMSEQS+NJ"),
        ]
        shared_dists = [0.1, 0.5, 1.0, 2.0]
        ics_dists = [0.1, 0.5, 1.0, 2.0, 3.0]
        wag_label = "WAG+G4 (nelsi_yule, rep=100)"
        ics_label = "ICS Full (v=0.3, rep=20)"
        nrf_suptitle = "ICS Full vs WAG+G4: Topological Error (nRF) across Methods (NELSI v=0.3, taxa=20, L=500)"
        model_suptitle = "Models Selected by MSA+ML (IQ-TREE MFP) under ICS Full (NELSI v=0.3, L=500, rep=20 x 5 distances)"

    ics_df = pd.read_csv(ics_csv)
    wag_df = pd.read_csv(wag_csv)
    outdir.mkdir(parents=True, exist_ok=True)

    nrf_plot = outdir / "ics_vs_wag_nrf_errorbar.png"
    model_plot = outdir / "ics_msa_ml_selected_models.png"

    plot_ics_vs_wag_nrf(
        ics_df,
        wag_df,
        nrf_plot,
        panels=panels,
        shared_dists=shared_dists,
        ics_dists=ics_dists,
        wag_label=wag_label,
        ics_label=ics_label,
        suptitle=nrf_suptitle,
    )
    plot_selected_models(ics_df, model_plot, length=500, suptitle=model_suptitle)

    print(f"Saved: {nrf_plot}")
    print(f"Saved: {model_plot}")


if __name__ == "__main__":
    main()
