#!/usr/bin/env python3
"""
Generate publication-quality benchmark plots from `graph/all_graph_benchmark_results.csv`.

Produces:
  1. Evolutionary distance (D) sweep (default: N=32, L=500, v=0.6, LBA=1x)
     - 01a_distance_nrf_core3.png (PWA+NJ, MSA+ML, MSA+NJ)
     - 01b_distance_nrf_all.png   (all 11 pipelines)
  2. Pairwise scatter plots (x=PWA+NJ nRF, y=MSA nRF) colored by D with per-D win rates
     - 02a_scatter_pwa_vs_msaml_by_D.png (y=MSA+ML)
     - 02b_scatter_pwa_vs_msanj_by_D.png (y=MSA+NJ)
     - win_rates_pwa_vs_msa_by_D.csv
  3. LBA sweep at D=1.0 (LBA in {1, 3, 5}, N=32, L=500, v=0.6)
     - 03a_lba_D1_nrf_core3.png / 03b_lba_D1_nrf_all.png
  4. NELSI v sweep at D=1.0 (v in {0.0, 0.3, 0.6, 1.0}, N=32, L=500, LBA=1x)
     - 04a_nelsi_v_D1_nrf_core3.png / 04b_nelsi_v_D1_nrf_all.png
  5. Sequence length sweep at D=1.0 (L in {300, 500, 1000, 1500}, N=32, v=0.6, LBA=1x)
     - 05a_length_D1_nrf_core3.png / 05b_length_D1_nrf_all.png
  6. Taxa count sweep at D=1.0 (N in {16, 32, 64, ...}, L=500, v=0.6, LBA=1x)
     - 06a_taxa_D1_nrf_core3.png / 06b_taxa_D1_nrf_all.png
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

CORE3_PIPELINES: List[str] = ["PWA+NJ", "MSA+NJ", "MSA+ML"]
CORE4_PIPELINES: List[str] = ["PWA+NJ", "MSA+NJ", "MSA+ML", "GS"]

ALL_PIPELINES_ORDER: List[str] = [
    "MSA+ML",
    "MSA+ML_WAG_G4",
    "MSA+NJ",
    "MSA+NJ+NNI+SPR",
    "PWA+NJ",
    "PWA+NJ+NNI+SPR",
    "PWA_LOCAL+NJ",
    "PWA_LOCAL+NJ+NNI+SPR",
    "MMSEQS+NJ",
    "MMSEQS+NJ+NNI+SPR",
    "GS",
]

PIPELINE_LABELS: Dict[str, str] = {
    "MSA+ML": "MSA+ML (IQ-TREE MFP)",
    "MSA+ML_WAG_G4": "MSA+ML (WAG+G4)",
    "MSA+NJ": "MSA+NJ (Poisson)",
    "MSA+NJ+NNI+SPR": "MSA+NJ + FastME (NNI+SPR)",
    "PWA+NJ": "PSA+NJ (NW Global, Poisson, 10/1)",
    "PWA+NJ+NNI+SPR": "PSA+NJ (Global) + FastME (NNI+SPR)",
    "PWA_LOCAL+NJ": "PSA+NJ (SW Local, Poisson, 10/1)",
    "PWA_LOCAL+NJ+NNI+SPR": "PSA+NJ (Local) + FastME (NNI+SPR)",
    "MMSEQS+NJ": "PSA+NJ (MMseqs2 SSS linear)",
    "MMSEQS+NJ+NNI+SPR": "PSA+NJ (SSS linear) + FastME (NNI+SPR)",
    "GS": "GS (Graph Splitting)",
}

PIPELINE_STYLES: Dict[str, Tuple[str, str, str]] = {
    "MSA+ML": ("#1f77b4", "o", "-"),
    "MSA+ML_WAG_G4": ("#17becf", "s", "--"),
    "MSA+NJ": ("#2ca02c", "^", "-"),
    "MSA+NJ+NNI+SPR": ("#98df8a", "^", ":"),
    "PWA+NJ": ("#d62728", "D", "-"),
    "PWA+NJ+NNI+SPR": ("#ff9896", "D", ":"),
    "PWA_LOCAL+NJ": ("#9467bd", "v", "-"),
    "PWA_LOCAL+NJ+NNI+SPR": ("#c5b0d5", "v", ":"),
    "MMSEQS+NJ": ("#ff7f0e", "P", "-"),
    "MMSEQS+NJ+NNI+SPR": ("#ffbb78", "P", ":"),
    "GS": ("#7f7f7f", "X", "-."),
}


def _setup_style() -> None:
    """Configure publication-ready Matplotlib font and layout defaults."""
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.labelsize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9.5,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def _aggregate_by_x(
    df: pd.DataFrame,
    x_col: str,
    pipelines: Sequence[str],
) -> pd.DataFrame:
    """
    Compute mean, SD, SE, and replicate count of nRF grouped by pipeline and x_col.

    Parameters
    ----------
    df : pd.DataFrame
        Filtered benchmark dataframe containing `pipeline`, `x_col`, and `nrf_distance` [unitless].
    x_col : str
        Grouping column for the x-axis (e.g., 'distance', 'lba_ratio', 'nelsi_v', 'length', 'num_taxa').
    pipelines : Sequence[str]
        Pipelines to include in aggregation.

    Returns
    -------
    pd.DataFrame
        Aggregated statistics with columns `pipeline`, `x_col`, `mean`, `std`, `count`, `se`.
    """
    sub = df[df["pipeline"].isin(pipelines)].copy()
    agg = (
        sub.groupby(["pipeline", x_col], as_index=False)["nrf_distance"]
        .agg(["mean", "std", "count"])
        .reset_index(drop=True)
    )
    # pandas groupby(..., as_index=False).agg([...]) varies across versions; normalize cleanly:
    agg = (
        sub.groupby(["pipeline", x_col])["nrf_distance"]
        .agg(mean="mean", std="std", count="count")
        .reset_index()
        .sort_values(["pipeline", x_col])
    )
    agg["se"] = agg["std"] / np.sqrt(agg["count"].clip(lower=1))
    return agg


def _plot_sweep_errorbar(
    df: pd.DataFrame,
    x_col: str,
    x_label: str,
    title: str,
    pipelines: Sequence[str],
    out_path: Path,
    x_tick_labels: Optional[Dict[float, str]] = None,
    normalize_to_x: Optional[float] = None,
    norm_label: str = "Default",
) -> pd.DataFrame:
    """
    Plot Mean +/- SE error-bar line chart for nRF across a sweep parameter.

    Parameters
    ----------
    df : pd.DataFrame
        Pre-filtered dataframe for the target sweep.
    x_col : str
        Column name for x-axis values.
    x_label : str
        Formatted x-axis label.
    title : str
        Figure title.
    pipelines : Sequence[str]
        Ordered list of pipeline names to plot.
    out_path : Path
        Destination PNG file path.
    x_tick_labels : Optional[Dict[float, str]], optional
        Optional mapping from numeric x-values to custom tick strings.
    normalize_to_x : Optional[float], optional
        If provided, normalize each pipeline's mean and SE by its mean nRF at
        `x_col == normalize_to_x` so the default condition equals 1.0.

    Returns
    -------
    pd.DataFrame
        Aggregated summary table used for the plot.
    """
    agg = _aggregate_by_x(df, x_col=x_col, pipelines=pipelines)
    if normalize_to_x is not None:
        ref_rows = agg[np.isclose(agg[x_col].astype(float), float(normalize_to_x))]
        ref_map = dict(zip(ref_rows["pipeline"], ref_rows["mean"]))
        agg["ref_mean"] = agg["pipeline"].map(ref_map)
        agg = agg[agg["ref_mean"] > 0].copy()
        agg["mean"] = agg["mean"] / agg["ref_mean"]
        agg["std"] = agg["std"] / agg["ref_mean"]
        agg["se"] = agg["se"] / agg["ref_mean"]

    x_vals = sorted(agg[x_col].unique())
    use_categorical = len(x_vals) <= 5 and x_col in ("length", "num_taxa", "lba_ratio", "nelsi_v")

    fig, ax = plt.subplots(figsize=(9.0 if len(pipelines) > 4 else 8.2, 5.4))
    x_pos_map = {v: idx for idx, v in enumerate(x_vals)} if use_categorical else {v: v for v in x_vals}

    # Slight horizontal jitter only when many overlapping lines are drawn
    n_p = len(pipelines)
    jitter_span = 0.06 if use_categorical else 0.0

    if normalize_to_x is not None:
        ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.1, alpha=0.7, zorder=1)

    for p_idx, pipe in enumerate(pipelines):
        sub = agg[agg["pipeline"] == pipe].sort_values(x_col)
        if sub.empty:
            continue
        color, marker, linestyle = PIPELINE_STYLES.get(pipe, ("#333333", "o", "-"))
        jitter = ((p_idx - (n_p - 1) / 2.0) / max(1, n_p - 1)) * jitter_span if n_p > 1 else 0.0
        xs = [x_pos_map[v] + jitter for v in sub[x_col]]
        base_label = PIPELINE_LABELS.get(pipe, pipe)
        if normalize_to_x is None and len(sub) >= 2:
            delta_nrf = float(sub["mean"].iloc[-1]) - float(sub["mean"].iloc[0])
            legend_label = f"{base_label} [Δ={delta_nrf:+.4f}]"
        else:
            legend_label = base_label
        ax.errorbar(
            xs,
            sub["mean"],
            yerr=sub["se"],
            label=legend_label,
            color=color,
            marker=marker,
            linestyle=linestyle,
            linewidth=1.9 if pipe in CORE3_PIPELINES else 1.4,
            markersize=6.2 if pipe in CORE3_PIPELINES else 5.0,
            capsize=3.0,
            alpha=0.95 if pipe in CORE3_PIPELINES else 0.85,
        )

    if use_categorical:
        ax.set_xticks([x_pos_map[v] for v in x_vals])
        if x_tick_labels:
            ax.set_xticklabels([x_tick_labels.get(v, str(v)) for v in x_vals])
        else:
            ax.set_xticklabels([f"{v:g}" if isinstance(v, float) else str(v) for v in x_vals])
    else:
        ax.set_xticks(x_vals)
        ax.set_xticklabels([f"{v:g}" for v in x_vals])

    ax.set_xlabel(x_label)
    ax.set_ylabel(
        f"Relative nRF ({norm_label} = 1.0, Mean ± SE)"
        if normalize_to_x is not None
        else "Normalized RF Distance (nRF, Mean ± SE)"
    )
    ax.set_title(title, pad=12)
    ax.set_ylim(bottom=0.0)
    ax.grid(True, linestyle="--", alpha=0.35)

    if len(pipelines) > 4:
        ax.legend(
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=True,
            framealpha=0.92,
        )
    else:
        ax.legend(loc="best", frameon=True, framealpha=0.92)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return agg


def _plot_scatter_with_win_rates(
    df_default: pd.DataFrame,
    msa_pipeline: str,
    out_path: Path,
) -> pd.DataFrame:
    """
    Plot pairwise nRF scatter (x = PWA+NJ, y = MSA pipeline) colored by D
    with per-D win-rate annotations.

    Parameters
    ----------
    df_default : pd.DataFrame
        Default condition dataframe (N=32, L=500, v=0.6, LBA=1x).
    msa_pipeline : str
        MSA pipeline name for y-axis ('MSA+ML' or 'MSA+NJ').
    out_path : Path
        Destination PNG path.

    Returns
    -------
    pd.DataFrame
        Per-distance win-rate summary dataframe.
    """
    sub = df_default[df_default["pipeline"].isin(["PWA+NJ", msa_pipeline])].copy()
    piv = sub.pivot_table(
        index=["distance", "replicate"],
        columns="pipeline",
        values="nrf_distance",
        aggfunc="first",
    ).dropna().reset_index()

    distances = sorted(piv["distance"].unique())
    cmap = plt.get_cmap("viridis", len(distances))

    fig, ax = plt.subplots(figsize=(7.8, 6.4))

    max_val = max(float(piv["PWA+NJ"].max()), float(piv[msa_pipeline].max()), 0.5)
    lim = min(1.05, max_val * 1.06)
    ax.plot([0.0, lim], [0.0, lim], color="#444444", linestyle="--", linewidth=1.2, zorder=1, label="y = x (Tie)")

    win_rows: List[Dict[str, float | int | str]] = []
    rng = np.random.default_rng(42)

    for idx, dist in enumerate(distances):
        d_sub = piv[piv["distance"] == dist]
        x = d_sub["PWA+NJ"].to_numpy(dtype=float)
        y = d_sub[msa_pipeline].to_numpy(dtype=float)

        n_total = len(d_sub)
        psa_wins = int(np.sum(x < y - 1e-12))
        msa_wins = int(np.sum(y < x - 1e-12))
        ties = n_total - psa_wins - msa_wins
        psa_rate = psa_wins / n_total * 100.0
        msa_rate = msa_wins / n_total * 100.0
        tie_rate = ties / n_total * 100.0

        win_rows.append(
            {
                "msa_pipeline": msa_pipeline,
                "distance": float(dist),
                "n_pairs": n_total,
                "psa_wins": psa_wins,
                "msa_wins": msa_wins,
                "ties": ties,
                "psa_win_rate_pct": round(psa_rate, 2),
                "msa_win_rate_pct": round(msa_rate, 2),
                "tie_rate_pct": round(tie_rate, 2),
                "mean_pwa_nrf": round(float(np.mean(x)), 4),
                "mean_msa_nrf": round(float(np.mean(y)), 4),
                "mean_diff_psa_minus_msa": round(float(np.mean(x - y)), 4),
            }
        )

        # Tiny visual jitter so identical discrete nRF points do not completely occlude each other
        jx = np.clip(x + rng.normal(0.0, 0.003, size=n_total), 0.0, lim)
        jy = np.clip(y + rng.normal(0.0, 0.003, size=n_total), 0.0, lim)
        label = f"D={dist:g} (PSA {psa_rate:.0f}% / Tie {tie_rate:.0f}% / MSA {msa_rate:.0f}%)"
        ax.scatter(
            jx,
            jy,
            color=cmap(idx),
            s=24,
            alpha=0.68,
            edgecolors="none",
            label=label,
            zorder=2,
        )

    ax.set_xlim(-0.02, lim)
    ax.set_ylim(-0.02, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("PSA+NJ (NW Global, Poisson, 10/1) nRF")
    ax.set_ylabel(f"{PIPELINE_LABELS.get(msa_pipeline, msa_pipeline)} nRF")
    ax.set_title(
        f"Per-Replicate nRF: PSA+NJ vs {msa_pipeline} (N=32, L=500, v=0.6, LBA=1x)\n"
        "Points below y = x indicate PSA+NJ < MSA (PSA wins)",
        pad=10,
    )
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(
        title="Distance D (Win Rates)",
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        frameon=True,
        framealpha=0.94,
    )

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return pd.DataFrame(win_rows)


def main() -> None:
    """CLI entry point to generate all benchmark plots and win-rate summary CSV."""
    parser = argparse.ArgumentParser(description="Generate benchmark plots from all_graph_benchmark_results.csv")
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
        help="Output directory for PNG plots and win-rate CSV",
    )
    args = parser.parse_args()

    _setup_style()
    df = pd.read_csv(args.csv)

    # 1. Default condition (N=32, L=500, v=0.6, lba=1.0) across evolutionary distance D
    df_default = df[
        (df["num_taxa"] == 32)
        & (df["length"] == 500)
        & (np.isclose(df["nelsi_v"], 0.6))
        & (np.isclose(df["lba_ratio"], 1.0))
    ].copy()

    _plot_sweep_errorbar(
        df_default,
        x_col="distance",
        x_label="Evolutionary Distance (D, substitutions/site)",
        title="Evolutionary Distance vs nRF (Core 3 Methods; N=32, L=500, v=0.6, LBA=1x)",
        pipelines=CORE3_PIPELINES,
        out_path=args.outdir / "01a_distance_nrf_core3.png",
    )
    _plot_sweep_errorbar(
        df_default,
        x_col="distance",
        x_label="Evolutionary Distance (D, substitutions/site)",
        title="Evolutionary Distance vs nRF (Core 4 Methods; N=32, L=500, v=0.6, LBA=1x)",
        pipelines=CORE4_PIPELINES,
        out_path=args.outdir / "01c_distance_nrf_core4.png",
    )
    _plot_sweep_errorbar(
        df_default,
        x_col="distance",
        x_label="Evolutionary Distance (D, substitutions/site)",
        title="Evolutionary Distance vs nRF (All 11 Methods; N=32, L=500, v=0.6, LBA=1x)",
        pipelines=ALL_PIPELINES_ORDER,
        out_path=args.outdir / "01b_distance_nrf_all.png",
    )

    # 2. Pairwise scatter plots (PWA+NJ vs MSA+ML and MSA+NJ) with per-D win rates
    win_msaml = _plot_scatter_with_win_rates(
        df_default,
        msa_pipeline="MSA+ML",
        out_path=args.outdir / "02a_scatter_pwa_vs_msaml_by_D.png",
    )
    win_msanj = _plot_scatter_with_win_rates(
        df_default,
        msa_pipeline="MSA+NJ",
        out_path=args.outdir / "02b_scatter_pwa_vs_msanj_by_D.png",
    )
    win_df = pd.concat([win_msaml, win_msanj], ignore_index=True)
    win_df.to_csv(args.outdir / "win_rates_pwa_vs_msa_by_D.csv", index=False)

    # 3-6. Sweeps at D in {0.5, 1.0, 1.5} (raw + default-normalized)
    lba_labels = {1.0: "1x", 3.0: "3x", 5.0: "5x"}
    for dist_val, dist_tag in [(0.5, "D05"), (1.0, "D1"), (1.5, "D15")]:
        sweep_specs = [
            (
                "03", "lba",
                df[np.isclose(df["distance"], dist_val) & (df["num_taxa"] == 32) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 0.6)].copy(),
                "lba_ratio", "LBA Perturbation Ratio", f"LBA Ratio vs nRF at D={dist_val:g}",
                "N=32, L=500, v=0.6", lba_labels, 1.0, "Default",
            ),
            (
                "04", "nelsi_v",
                df[np.isclose(df["distance"], dist_val) & (df["num_taxa"] == 32) & (df["length"] == 500) & np.isclose(df["lba_ratio"], 1.0)].copy(),
                "nelsi_v", "NELSI Autocorrelated Rate Variance (v)", f"NELSI v vs nRF at D={dist_val:g}",
                "N=32, L=500, LBA=1x", None, 0.0, "v=0",
            ),
            (
                "05", "length",
                df[np.isclose(df["distance"], dist_val) & (df["num_taxa"] == 32) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0)].copy(),
                "length", "Sequence Length (L, amino acids)", f"Sequence Length vs nRF at D={dist_val:g}",
                "N=32, v=0.6, LBA=1x", None, 300.0, "L=300",
            ),
            (
                "06", "taxa",
                df[np.isclose(df["distance"], dist_val) & (df["length"] == 500) & np.isclose(df["nelsi_v"], 0.6) & np.isclose(df["lba_ratio"], 1.0)].copy(),
                "num_taxa", "Number of Taxa (N)", f"Taxa Count vs nRF at D={dist_val:g}",
                "L=500, v=0.6, LBA=1x", None, 16.0, "N=16",
            ),
        ]
        for prefix, slug, sub_df, x_col, x_label, title_base, cond_str, tick_lbls, default_x, norm_lbl in sweep_specs:
            method_groups = [
                ("core3", "a", "c", CORE3_PIPELINES, "Core 3 Methods"),
                ("all", "b", "d", ALL_PIPELINES_ORDER, "All 11 Methods"),
                ("core4", "e", "f", CORE4_PIPELINES, "Core 4 Methods"),
            ]
            for suffix, tag_raw, tag_norm, pipes, grp_lbl in method_groups:
                _plot_sweep_errorbar(
                    sub_df, x_col=x_col, x_label=x_label,
                    title=f"{title_base} ({grp_lbl}; {cond_str})",
                    pipelines=pipes, out_path=args.outdir / f"{prefix}{tag_raw}_{slug}_{dist_tag}_nrf_{suffix}.png",
                    x_tick_labels=tick_lbls,
                )
                _plot_sweep_errorbar(
                    sub_df, x_col=x_col, x_label=x_label,
                    title=f"{title_base} [{norm_lbl}=1.0] ({grp_lbl}; {cond_str})",
                    pipelines=pipes, out_path=args.outdir / f"{prefix}{tag_norm}_{slug}_{dist_tag}_nrf_norm_{suffix}.png",
                    x_tick_labels=tick_lbls, normalize_to_x=default_x, norm_label=norm_lbl,
                )

    print("Win rates summary:")
    print(win_df.to_string(index=False))
    print(f"\nAll plots saved under {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
