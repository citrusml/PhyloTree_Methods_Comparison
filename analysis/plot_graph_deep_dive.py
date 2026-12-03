#!/usr/bin/env python3
"""
Generate deep-dive diagnostic figures from `graph/all_graph_benchmark_results.csv`.

Produces 4 multi-panel figures (300 DPI) under `graph/plots/`:
  - `07_msa_accuracy_vs_distance.png`:
      Panel A: MSA accuracy (`sp_score`, `modeler_score`, `msa_length_ratio`, gap ratios, `sss_mean`) vs D.
      Panel B: `sp_score` across L, N, and nelsi_v sweeps vs D.
  - `08_sp_score_drives_crossover.png`:
      Panel A: Per-replicate `sp_score` vs `Delta nRF = nRF(PWA+NJ) - nRF(MSA+ML)` with binned Mean +/- SE.
      Panel B: IQ-TREE estimated `gamma_alpha` inflation & `MSA+ML (MFP)` vs `MSA+ML_WAG_G4` nRF across D.
  - `09_distance_matrix_quality_vs_D.png`:
      Panel A: Distance matrix Pearson correlation (`dist_corr`) vs D across 4 distance matrices.
      Panel B: Distance matrix bias (`dist_bias`) vs D across 4 distance matrices.
  - `10_lba_ds_bias_and_model_comparison.png`:
      Panel A: LBA topological attraction bias (`ds_distance - ds_true`) at D=1.5 across LBA ratios.
      Panel B: Overall nRF trajectories for the 7 distinct method families across D.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _setup_style() -> None:
    """Configure publication-ready Matplotlib formatting defaults."""
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.titlesize": 12.0,
            "axes.labelsize": 11.0,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.8,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def _mean_se(series: pd.Series) -> Tuple[float, float]:
    """
    Compute sample mean and standard error (SE) ignoring NaNs.

    Parameters
    ----------
    series : pd.Series
        Numeric values [unitless].

    Returns
    -------
    Tuple[float, float]
        Pair of (mean, standard_error) [unitless].
    """
    clean = series.dropna()
    n = len(clean)
    if n == 0:
        return np.nan, np.nan
    mean_val = float(clean.mean())
    se_val = float(clean.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
    return mean_val, se_val


def _agg_mean_se(df: pd.DataFrame, group_cols: Sequence[str], value_col: str) -> pd.DataFrame:
    """
    Aggregate mean, SD, count, and SE of `value_col` grouped by `group_cols`.

    Parameters
    ----------
    df : pd.DataFrame
        Input benchmark dataframe.
    group_cols : Sequence[str]
        Grouping column names.
    value_col : str
        Target numeric column name.

    Returns
    -------
    pd.DataFrame
        Aggregated dataframe with `mean`, `std`, `count`, `se`.
    """
    agg = (
        df.groupby(list(group_cols))[value_col]
        .agg(mean="mean", std="std", count="count")
        .reset_index()
    )
    agg["se"] = agg["std"] / np.sqrt(agg["count"].clip(lower=1))
    return agg


def plot_msa_accuracy_vs_distance(df: pd.DataFrame, out_path: Path) -> None:
    """
    Plot MSA alignment accuracy metrics and sweep comparisons across evolutionary distance.

    Parameters
    ----------
    df : pd.DataFrame
        Merged benchmark dataframe (`graph/all_graph_benchmark_results.csv`).
    out_path : Path
        Destination PNG file path.
    """
    df_def = df[
        (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & np.isclose(df["nelsi_v"], 0.6)
        & np.isclose(df["lba_ratio"], 1.0)
        & (df["pipeline"] == "MSA+ML")
    ].copy()

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    # Panel A: Alignment quality metrics on Default
    ax = axes[0]
    metrics: List[Tuple[str, str, str, str, str]] = [
        ("sp_score", "SP Score (MAFFT accuracy)", "#1f77b4", "o", "-"),
        ("modeler_score", "Modeler Score", "#17becf", "s", "-"),
        ("msa_length_ratio", "MSA Length Ratio (Est / True)", "#2ca02c", "^", "-"),
        ("sss_mean", "Mean SSS (w)", "#ff7f0e", "D", "-"),
        ("true_gap_ratio", "True MSA Gap Ratio", "#7f7f7f", "v", "--"),
        ("est_gap_ratio", "Est MSA Gap Ratio", "#d62728", "^", "--"),
    ]
    for col, label, color, marker, ls in metrics:
        agg = _agg_mean_se(df_def, ["distance"], col).sort_values("distance")
        ax.errorbar(
            agg["distance"],
            agg["mean"],
            yerr=agg["se"],
            label=label,
            color=color,
            marker=marker,
            linestyle=ls,
            linewidth=1.8,
            markersize=5.2,
            capsize=2.8,
        )

    ax.axvline(1.5, color="#333333", linestyle=":", linewidth=1.3, alpha=0.85)
    ax.text(
        1.54,
        0.92,
        "Crossover (D=1.5)\nSP ≈ 0.46, SSS ≈ 0.06",
        fontsize=8.8,
        color="#222222",
        va="top",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#cccccc", alpha=0.9),
    )
    ax.set_xlabel("Evolutionary Distance (D, substitutions/site)")
    ax.set_ylabel("Alignment / Similarity Metric (Mean ± SE, unitless)")
    ax.set_title("A. MAFFT Alignment Collapse & Over-Compression vs D\n(Default: N=32, L=500, v=0.6, LBA=1x)")
    ax.set_ylim(0.0, 1.05)
    ax.set_xticks([0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "1.5", "2", "3"])
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        fontsize=8.2,
        frameon=True,
        framealpha=0.94,
        ncol=2,
    )

    # Panel B: SP score across L, N, and nelsi_v sweeps
    ax = axes[1]
    sweep_lines: List[Tuple[pd.DataFrame, str, str, str, str]] = [
        (
            df[(df["num_taxa"] == 32) & (df["length"] == 300) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "Length L=300 (N=32, v=0.6)", "#1f77b4", "o", "--",
        ),
        (
            df[(df["num_taxa"] == 32) & (df["length"] == 1500) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "Length L=1500 (N=32, v=0.6)", "#1f77b4", "s", "-",
        ),
        (
            df[(df["num_taxa"] == 16) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "Taxa N=16 (L=500, v=0.6)", "#d62728", "^", "--",
        ),
        (
            df[(df["num_taxa"] == 64) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "Taxa N=64 (L=500, v=0.6)", "#d62728", "v", "-",
        ),
        (
            df[(df["num_taxa"] == 32) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 0.0) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "NELSI v=0.0 (N=32, L=500)", "#2ca02c", "D", "--",
        ),
        (
            df[(df["num_taxa"] == 32) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 1.0) & np.isclose(df["lba_ratio"], 1.0) & (df["pipeline"] == "MSA+ML")],
            "NELSI v=1.0 (N=32, L=500)", "#2ca02c", "P", "-",
        ),
    ]
    for sub, label, color, marker, ls in sweep_lines:
        agg = _agg_mean_se(sub, ["distance"], "sp_score").sort_values("distance")
        ax.errorbar(
            agg["distance"],
            agg["mean"],
            yerr=agg["se"],
            label=label,
            color=color,
            marker=marker,
            linestyle=ls,
            linewidth=1.7,
            markersize=5.0,
            capsize=2.5,
        )

    ax.set_xlabel("Evolutionary Distance (D, substitutions/site)")
    ax.set_ylabel("MAFFT SP Score (Mean ± SE, unitless)")
    ax.set_title("B. SP Score Across Length, Taxa, and NELSI v Sweeps\n(L Invariant; Taxa Helps at D≤1.0, Hurts at D=3.0)")
    ax.set_ylim(0.15, 1.05)
    ax.set_xticks([0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "1.5", "2", "3"])
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        fontsize=8.2,
        frameon=True,
        framealpha=0.94,
        ncol=2,
    )

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_sp_score_drives_crossover(df: pd.DataFrame, out_path: Path) -> None:
    """
    Plot causal link between SP score degradation, alpha inflation, and PSA/MSA crossover.

    Parameters
    ----------
    df : pd.DataFrame
        Merged benchmark dataframe.
    out_path : Path
        Destination PNG file path.
    """
    df_def = df[
        (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & np.isclose(df["nelsi_v"], 0.6)
        & np.isclose(df["lba_ratio"], 1.0)
    ].copy()

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    # Panel A: Per-replicate sp_score vs Delta nRF = nRF(PWA+NJ) - nRF(MSA+ML)
    ax = axes[0]
    piv = df_def[df_def["pipeline"].isin(["PWA+NJ", "MSA+ML"])].pivot_table(
        index=["distance", "replicate"],
        columns="pipeline",
        values="nrf_distance",
        aggfunc="first",
    ).dropna().reset_index()
    sp_map = (
        df_def[df_def["pipeline"] == "MSA+ML"]
        .set_index(["distance", "replicate"])["sp_score"]
    )
    piv["sp_score"] = [sp_map.loc[(d, r)] for d, r in zip(piv["distance"], piv["replicate"])]
    piv["delta_nrf"] = piv["PWA+NJ"] - piv["MSA+ML"]

    distances = sorted(piv["distance"].unique())
    cmap = plt.get_cmap("viridis", len(distances))
    for idx, dist in enumerate(distances):
        sub = piv[piv["distance"] == dist]
        ax.scatter(
            sub["sp_score"],
            sub["delta_nrf"],
            color=cmap(idx),
            s=18,
            alpha=0.45,
            edgecolors="none",
            label=f"D={dist:g}",
        )

    # Binned mean +/- SE curve
    bins = np.linspace(0.18, 1.00, 10)
    piv["sp_bin"] = pd.cut(piv["sp_score"], bins=bins)
    bin_rows: List[Tuple[float, float, float]] = []
    for _, grp in piv.groupby("sp_bin", observed=False):
        if len(grp) >= 5:
            m, se = _mean_se(grp["delta_nrf"])
            bin_rows.append((float(grp["sp_score"].mean()), m, se))
    if bin_rows:
        bx, bm, bse = zip(*bin_rows)
        ax.errorbar(
            bx,
            bm,
            yerr=bse,
            color="#d62728",
            marker="o",
            linewidth=2.2,
            markersize=5.5,
            capsize=3.2,
            label="Binned Mean ± SE",
            zorder=5,
        )

    ax.axhline(0.0, color="#222222", linestyle="--", linewidth=1.2)
    ax.axvline(0.50, color="#d62728", linestyle=":", linewidth=1.2, alpha=0.8)
    ax.text(0.22, -0.22, "PSA+NJ Wins (ΔnRF < 0)", fontsize=8.8, color="#b2182b", fontweight="bold")
    ax.text(0.62, 0.16, "MSA+ML Wins (ΔnRF > 0)", fontsize=8.8, color="#1f77b4", fontweight="bold")
    ax.set_xlabel("MAFFT SP Score (unitless)")
    ax.set_ylabel("ΔnRF = nRF(PWA+NJ) − nRF(MSA+ML) (unitless)")
    ax.set_title("A. SP Score vs Topology Advantage (700 Replicates)\nCrossover Occurs Around SP ≈ 0.50")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=8.0, ncol=2, frameon=True, framealpha=0.92)

    # Panel B: gamma_alpha inflation + MFP vs WAG+G4 nRF
    ax = axes[1]
    sub_ml = df_def[df_def["pipeline"] == "MSA+ML"].copy()
    agg_alpha = _agg_mean_se(sub_ml, ["distance"], "gamma_alpha").sort_values("distance")

    l1 = ax.errorbar(
        agg_alpha["distance"],
        agg_alpha["mean"],
        yerr=agg_alpha["se"],
        color="#9467bd",
        marker="D",
        linewidth=2.0,
        markersize=5.5,
        capsize=3.0,
        label="Estimated Gamma α (MSA+ML MFP)",
    )
    l2 = ax.axhline(1.0, color="#9467bd", linestyle=":", linewidth=1.3, label="True Generating α = 1.0")

    # Annotate % selecting WAG+G4 with staggered positions to avoid overlap
    wag_pct = (
        sub_ml.groupby("distance")["best_model_bic"]
        .apply(lambda s: float((s == "WAG+G4").mean() * 100.0))
        .to_dict()
    )
    ann_offsets: Dict[float, Tuple[float, float]] = {
        0.1: (0.04, -0.40),
        0.2: (0.14, 0.24),
        0.5: (0.0, 0.20),
        1.0: (0.0, 0.20),
        1.5: (0.0, 0.22),
        2.0: (0.0, -0.40),
        3.0: (-0.05, -0.45),
    }
    for _, row in agg_alpha.iterrows():
        d_val = float(row["distance"])
        y_val = float(row["mean"])
        pct = wag_pct.get(d_val, 0.0)
        dx, dy = ann_offsets.get(d_val, (0.0, 0.20))
        ax.annotate(
            f"WAG\n{pct:.0f}%",
            xy=(d_val, y_val),
            xytext=(d_val + dx, max(0.30, y_val + dy)),
            ha="center",
            fontsize=7.3,
            color="#4a1486",
            arrowprops=dict(arrowstyle="-", color="#9e9ac8", lw=0.7) if abs(dx) > 0.01 else None,
        )

    ax.set_xlabel("Evolutionary Distance (D, substitutions/site)")
    ax.set_ylabel("IQ-TREE Estimated Gamma Shape α (Mean ± SE, unitless)", color="#6a3d9a")
    ax.tick_params(axis="y", labelcolor="#6a3d9a")
    ax.set_ylim(0.0, 4.5)
    ax.set_xticks([0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "1.5", "2", "3"])
    ax.grid(True, linestyle="--", alpha=0.35)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    agg_mfp = _agg_mean_se(df_def[df_def["pipeline"] == "MSA+ML"], ["distance"], "nrf_distance").sort_values("distance")
    agg_wag = _agg_mean_se(df_def[df_def["pipeline"] == "MSA+ML_WAG_G4"], ["distance"], "nrf_distance").sort_values("distance")

    l3 = ax2.errorbar(
        agg_mfp["distance"],
        agg_mfp["mean"],
        yerr=agg_mfp["se"],
        color="#1f77b4",
        marker="o",
        linewidth=1.8,
        markersize=5.0,
        capsize=2.5,
        label="nRF: MSA+ML (MFP)",
    )
    l4 = ax2.errorbar(
        agg_wag["distance"],
        agg_wag["mean"],
        yerr=agg_wag["se"],
        color="#17becf",
        marker="s",
        linestyle="--",
        linewidth=1.8,
        markersize=5.0,
        capsize=2.5,
        label="nRF: MSA+ML (Fixed WAG+G4)",
    )
    ax2.set_ylabel("ML Topology Error nRF (Mean ± SE, unitless)", color="#1f77b4")
    ax2.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.set_ylim(0.0, 0.45)

    handles = [l1, l2, l3, l4]
    labels = [h.get_label() for h in handles]
    ax.legend(handles, labels, loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)
    ax.set_title("B. Alpha Inflation from MSA Collapse & MFP vs Fixed WAG+G4\n(Near-Identical nRF Proves MSA Error—Not Model Selection—Drives Decay)")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_distance_matrix_quality(df: pd.DataFrame, out_path: Path) -> None:
    """
    Plot distance matrix correlation (`dist_corr`) and bias (`dist_bias`) across D.

    Parameters
    ----------
    df : pd.DataFrame
        Merged benchmark dataframe.
    out_path : Path
        Destination PNG file path.
    """
    df_def = df[
        (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & np.isclose(df["nelsi_v"], 0.6)
        & np.isclose(df["lba_ratio"], 1.0)
    ].copy()

    specs: List[Tuple[str, str, str, str]] = [
        ("MSA+NJ", "MSA+NJ (Poisson)", "#2ca02c", "^"),
        ("PWA+NJ", "PSA+NJ (NW Global, Poisson, 10/1)", "#d62728", "D"),
        ("MMSEQS+NJ", "PSA+NJ (MMseqs2 SSS linear)", "#ff7f0e", "P"),
        ("PWA_LOCAL+NJ", "PSA+NJ (SW Local, Poisson, 10/1)", "#9467bd", "v"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
    for panel_idx, (col, ylabel, title) in enumerate(
        [
            ("dist_corr", "Pearson Correlation with True Patristic Matrix (Mean ± SE)", "A. Distance Matrix Correlation vs D"),
            ("dist_bias", "Mean Distance Bias (Est − True, substitutions/site)", "B. Distance Matrix Saturation Bias vs D"),
        ]
    ):
        ax = axes[panel_idx]
        for pipe, label, color, marker in specs:
            agg = _agg_mean_se(df_def[df_def["pipeline"] == pipe], ["distance"], col).sort_values("distance")
            ax.errorbar(
                agg["distance"],
                agg["mean"],
                yerr=agg["se"],
                label=label,
                color=color,
                marker=marker,
                linewidth=1.9,
                markersize=5.6,
                capsize=3.0,
            )
        if col == "dist_bias":
            ax.axhline(0.0, color="#444444", linestyle="--", linewidth=1.1)
        ax.set_xlabel("Evolutionary Distance (D, substitutions/site)")
        ax.set_ylabel(ylabel)
        ax.set_title(f"{title}\n(Default: N=32, L=500, v=0.6, LBA=1x)")
        ax.set_xticks([0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0])
        ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "1.5", "2", "3"])
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(loc="best", fontsize=8.4, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_lba_ds_and_method_families(df: pd.DataFrame, out_path: Path) -> None:
    """
    Plot LBA attraction bias (`ds_distance - ds_true`) and clean 7-method trajectories across D.

    Parameters
    ----------
    df : pd.DataFrame
        Merged benchmark dataframe.
    out_path : Path
        Destination PNG file path.
    """
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    # Panel A: LBA attraction bias (ds_distance - ds_true) at D=1.5
    ax = axes[0]
    df_lba = df[
        np.isclose(df["distance"], 1.5)
        & (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & np.isclose(df["nelsi_v"], 0.6)
    ].copy()
    df_lba["ds_bias"] = df_lba["ds_distance"] - df_lba["ds_true"]

    lba_specs: List[Tuple[str, str, str, str]] = [
        ("MSA+ML", "MSA+ML (IQ-TREE MFP)", "#1f77b4", "o"),
        ("MSA+NJ", "MSA+NJ (Poisson)", "#2ca02c", "^"),
        ("PWA+NJ", "PSA+NJ (NW Global, Poisson)", "#d62728", "D"),
        ("MMSEQS+NJ", "PSA+NJ (MMseqs2 SSS linear)", "#ff7f0e", "P"),
        ("GS", "GS (Graph Splitting)", "#7f7f7f", "X"),
    ]
    x_pos = {1.0: 0, 3.0: 1, 5.0: 2}
    for idx, (pipe, label, color, marker) in enumerate(lba_specs):
        agg = _agg_mean_se(df_lba[df_lba["pipeline"] == pipe], ["lba_ratio"], "ds_bias").sort_values("lba_ratio")
        jitter = (idx - 2) * 0.02
        xs = [x_pos[float(v)] + jitter for v in agg["lba_ratio"]]
        ax.errorbar(
            xs,
            agg["mean"],
            yerr=agg["se"],
            label=label,
            color=color,
            marker=marker,
            linewidth=1.9,
            markersize=5.8,
            capsize=3.0,
        )

    ax.axhline(0.0, color="#333333", linestyle="--", linewidth=1.1)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["1x", "3x", "5x"])
    ax.set_xlabel("LBA Perturbation Ratio")
    ax.set_ylabel("Δd_s = ds_est − ds_true (steps, Mean ± SE)")
    ax.set_title("A. Long-Branch Attraction Bias at D=1.5\n(Negative Δd_s Indicates Long Branches Pulled Together)")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="lower left", fontsize=8.4, frameon=True, framealpha=0.92)

    # Panel B: Clean 7 distinct method families across D (no overlapping +NNI+SPR)
    ax = axes[1]
    df_def = df[
        (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & np.isclose(df["nelsi_v"], 0.6)
        & np.isclose(df["lba_ratio"], 1.0)
    ].copy()
    fam_specs: List[Tuple[str, str, str, str, str]] = [
        ("MSA+ML", "MSA+ML (IQ-TREE MFP)", "#1f77b4", "o", "-"),
        ("MSA+ML_WAG_G4", "MSA+ML (Fixed WAG+G4)", "#17becf", "s", "--"),
        ("MSA+NJ", "MSA+NJ (Poisson)", "#2ca02c", "^", "-"),
        ("PWA+NJ", "PSA+NJ (NW Global, Poisson, 10/1)", "#d62728", "D", "-"),
        ("MMSEQS+NJ", "PSA+NJ (MMseqs2 SSS linear)", "#ff7f0e", "P", "-"),
        ("PWA_LOCAL+NJ", "PSA+NJ (SW Local, Poisson, 10/1)", "#9467bd", "v", "-"),
        ("GS", "GS (Graph Splitting)", "#7f7f7f", "X", "-."),
    ]
    for pipe, label, color, marker, ls in fam_specs:
        agg = _agg_mean_se(df_def[df_def["pipeline"] == pipe], ["distance"], "nrf_distance").sort_values("distance")
        ax.errorbar(
            agg["distance"],
            agg["mean"],
            yerr=agg["se"],
            label=label,
            color=color,
            marker=marker,
            linestyle=ls,
            linewidth=1.8,
            markersize=5.2,
            capsize=2.8,
        )

    ax.set_xlabel("Evolutionary Distance (D, substitutions/site)")
    ax.set_ylabel("Normalized RF Distance (nRF, Mean ± SE)")
    ax.set_title("B. 7 Distinct Method Families Across Evolutionary Distance\n(Default: N=32, L=500, v=0.6, LBA=1x)")
    ax.set_ylim(0.0, 0.70)
    ax.set_xticks([0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "1.5", "2", "3"])
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """CLI entry point to generate the 4 deep-dive diagnostic plots."""
    parser = argparse.ArgumentParser(description="Generate deep-dive diagnostic plots.")
    parser.add_argument(
        "--csv",
        type=Path,
        default=Path("graph/all_graph_benchmark_results.csv"),
        help="Input merged benchmark CSV path",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("graph/plots"),
        help="Output directory for PNG plots",
    )
    args = parser.parse_args()

    _setup_style()
    df = pd.read_csv(args.csv)

    plot_msa_accuracy_vs_distance(df, args.outdir / "07_msa_accuracy_vs_distance.png")
    plot_sp_score_drives_crossover(df, args.outdir / "08_sp_score_drives_crossover.png")
    plot_distance_matrix_quality(df, args.outdir / "09_distance_matrix_quality_vs_D.png")
    plot_lba_ds_and_method_families(df, args.outdir / "10_lba_ds_bias_and_model_comparison.png")

    print(f"Deep-dive plots saved under {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
