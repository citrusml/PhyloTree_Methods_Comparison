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
import matplotlib.font_manager as fm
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


SLIDE_PALETTE: List[str] = [
    "#FF4B00",
    "#005AFF",
    "#03AF7A",
    "#4DC4FF",
    "#F6AA00",
    "#FFF100",
    "#000000",
    "#990099",
    "#84919E",
]

SLIDE_LABELS: Dict[str, str] = {
    "MSA+ML": "MSA+ML",
    "MSA+ML_WAG_G4": "MSA+ML (WAG+G4)",
    "MSA+NJ": "MSA+NJ",
    "MSA+NJ+NNI+SPR": "MSA+NJ + FastME",
    "PWA+NJ": "PSA+NJ",
    "PWA+NJ+NNI+SPR": "PSA+NJ + FastME",
    "PWA_LOCAL+NJ": "PSA+NJ (Local)",
    "PWA_LOCAL+NJ+NNI+SPR": "PSA+NJ (Local) + FastME",
    "MMSEQS+NJ": "PSA+NJ (MMseqs2)",
    "MMSEQS+NJ+NNI+SPR": "PSA+NJ (MMseqs2) + FastME",
    "GS": "GS",
}

SLIDE_CORE3_STYLES: Dict[str, Tuple[str, str, str]] = {
    "PWA+NJ": (SLIDE_PALETTE[0], "o", "-"),
    "MSA+NJ": (SLIDE_PALETTE[1], "^", "-"),
    "MSA+ML": (SLIDE_PALETTE[2], "s", "-"),
    "GS": (SLIDE_PALETTE[3], "X", "-"),
}


def _register_slide_fonts() -> bool:
    """Register Segoe UI and Cambria / Cambria Math fonts if cached or bundled."""
    cache_dir = Path.home() / ".cache" / "phylotree_fonts"
    font_paths = [
        cache_dir / "Segoe_UI_Regular.ttf",
        cache_dir / "Cambria.ttf",
        cache_dir / "Cambria_Math.ttf",
        Path("/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts/Cambriai.ttf"),
        Path("/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts/Cambriab.ttf"),
    ]
    loaded_segoe = False
    for fp in font_paths:
        if fp.exists():
            fm.fontManager.addfont(str(fp))
            if "Segoe_UI" in fp.name:
                loaded_segoe = True
    return loaded_segoe


def _setup_style(slide: bool = False) -> None:
    """Configure publication-ready or slide-ready Matplotlib font and layout defaults."""
    if slide:
        has_segoe = _register_slide_fonts()
        text_color = "#282828"
        rc_updates = {
            "font.size": 16,
            "axes.titlesize": 24,
            "axes.labelsize": 24,
            "xtick.labelsize": 18,
            "ytick.labelsize": 18,
            "legend.fontsize": 20,
            "text.color": text_color,
            "axes.labelcolor": text_color,
            "axes.edgecolor": text_color,
            "xtick.color": text_color,
            "ytick.color": text_color,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
        if has_segoe:
            rc_updates.update(
                {
                    "font.family": ["Segoe UI", "Cambria Math", "DejaVu Sans"],
                    "mathtext.fontset": "custom",
                    "mathtext.default": "regular",
                    "mathtext.rm": "Cambria Math",
                    "mathtext.it": "Cambria:italic",
                    "mathtext.bf": "Cambria:bold",
                    "mathtext.sf": "Segoe UI",
                }
            )
        plt.rcParams.update(rc_updates)
        return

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
    slide: bool = False,
    legend_loc: str = "best",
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
    use_categorical = len(x_vals) <= 6 and x_col in ("length", "num_taxa", "lba_ratio", "nelsi_v")

    fig, ax = plt.subplots(figsize=(9.6 if slide else (9.0 if len(pipelines) > 4 else 8.2), 6.0 if slide else 5.4))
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
        if slide and pipe in SLIDE_CORE3_STYLES:
            color, marker, linestyle = SLIDE_CORE3_STYLES[pipe]
        elif slide and len(pipelines) <= len(SLIDE_PALETTE):
            _, marker, linestyle = PIPELINE_STYLES.get(pipe, ("#333333", "o", "-"))
            color = SLIDE_PALETTE[p_idx]
        else:
            color, marker, linestyle = PIPELINE_STYLES.get(pipe, ("#333333", "o", "-"))
        jitter = ((p_idx - (n_p - 1) / 2.0) / max(1, n_p - 1)) * jitter_span if n_p > 1 else 0.0
        xs = [x_pos_map[v] + jitter for v in sub[x_col]]
        base_label = (SLIDE_LABELS if slide else PIPELINE_LABELS).get(pipe, pipe)
        if normalize_to_x is None and len(sub) >= 2:
            delta_nrf = float(sub["mean"].iloc[-1]) - float(sub["mean"].iloc[0])
            if slide:
                legend_label = f"{base_label} [$\U0001d6e5={delta_nrf:+.4f}$]"
            else:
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
            linewidth=(2.6 if slide else 1.9) if pipe in CORE4_PIPELINES else (2.0 if slide else 1.4),
            markersize=(8.5 if slide else 6.2) if pipe in CORE4_PIPELINES else (6.8 if slide else 5.0),
            capsize=3.5 if slide else 3.0,
            alpha=0.95 if pipe in CORE4_PIPELINES else 0.85,
        )

    if use_categorical:
        ax.set_xticks([x_pos_map[v] for v in x_vals])
        if x_tick_labels:
            ax.set_xticklabels([x_tick_labels.get(v, str(v)) for v in x_vals])
        else:
            ax.set_xticklabels([f"{v:g}" if isinstance(v, float) else str(v) for v in x_vals])
    else:
        ax.set_xticks(x_vals)
        ax.set_xticklabels(
            [
                "" if (slide and x_col == "distance" and np.isclose(float(v), 0.2)) else f"{v:g}"
                for v in x_vals
            ]
        )

    ax.set_xlabel(x_label)
    if normalize_to_x is not None:
        ax.set_ylabel(f"Relative nRF ({norm_label} = 1.0, Mean ± SE)")
    elif slide:
        ax.set_ylabel("nRF (Mean ± SE, lower is better)")
    else:
        ax.set_ylabel("Normalized RF Distance (nRF, Mean ± SE, lower is better)")
    if not slide and title:
        ax.set_title(title, pad=12)
    ax.set_ylim(bottom=0.0)
    ax.grid(True, linestyle="--", alpha=0.35)

    legend_title = (
        ("$\U0001d6e5$ = nRF(right) − nRF(left)" if slide else "Δ = nRF(right) − nRF(left)")
        if normalize_to_x is None
        else None
    )
    legend_title_fs = 20 if slide else plt.rcParams.get("legend.fontsize", 10)
    if len(pipelines) > 4:
        ax.legend(
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=True,
            framealpha=0.92,
            title=legend_title,
            title_fontsize=legend_title_fs,
        )
    elif slide and len(pipelines) == 4 and x_col == "num_taxa":
        ax.legend(
            loc="lower left",
            frameon=True,
            framealpha=0.92,
            ncol=2,
            columnspacing=1.0,
            handletextpad=0.4,
            title=legend_title,
            title_fontsize=legend_title_fs,
        )
    else:
        ax.legend(
            loc=legend_loc,
            frameon=True,
            framealpha=0.92,
            title=legend_title,
            title_fontsize=legend_title_fs,
        )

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


def _plot_distance_model_comparison(
    df_solid: pd.DataFrame,
    df_dotted: pd.DataFrame,
    solid_tag: str,
    dotted_tag: str,
    out_path: Path,
    pipelines: Sequence[str] = CORE3_PIPELINES,
    slide: bool = True,
) -> None:
    """Plot 01a/01c-style Evolutionary Distance vs nRF comparing dotted (WAG+G4) vs solid (ICS+G4)."""
    agg_s = _aggregate_by_x(df_solid, x_col="distance", pipelines=pipelines)
    agg_d = _aggregate_by_x(df_dotted, x_col="distance", pipelines=pipelines)
    x_vals = sorted(agg_s["distance"].unique())

    fig, ax = plt.subplots(figsize=(9.6 if slide else 8.2, 6.0 if slide else 5.4))

    for pipe in pipelines:
        color, marker, _ = SLIDE_CORE3_STYLES[pipe]
        base_label = SLIDE_LABELS.get(pipe, pipe)
        for agg_df, lstyle, tag, alpha_v, zord in [
            (agg_s, ":", solid_tag, 0.85, 3),
            (agg_d, "-", dotted_tag, 0.95, 4),
        ]:
            sub = agg_df[agg_df["pipeline"] == pipe].sort_values("distance")
            if sub.empty:
                continue
            ax.errorbar(
                sub["distance"],
                sub["mean"],
                yerr=sub["se"],
                label=f"{base_label} ({tag})",
                color=color,
                marker=marker,
                linestyle=lstyle,
                linewidth=2.6,
                markersize=8.5,
                capsize=3.5,
                alpha=alpha_v,
                zorder=zord,
            )

    ax.set_xticks(x_vals)
    ax.set_xticklabels(
        ["" if (slide and np.isclose(float(v), 0.2)) else f"{v:g}" for v in x_vals]
    )
    ax.set_xlabel("Evolutionary Distance (\U0001d437, substitutions/site)" if slide else "Evolutionary Distance (D, substitutions/site)")
    ax.set_ylabel("nRF (Mean ± SE, lower is better)" if slide else "Normalized RF Distance (nRF, Mean ± SE, lower is better)")
    ax.set_ylim(bottom=0.0)
    ax.grid(True, linestyle="--", alpha=0.35)
    if len(pipelines) > 3:
        ax.legend(
            loc="lower right",
            frameon=True,
            framealpha=0.92,
            fontsize=13.5 if slide else 8.5,
            ncol=2,
            columnspacing=1.0,
            handletextpad=0.4,
        )
    else:
        ax.legend(
            loc="upper left",
            frameon=True,
            framealpha=0.92,
            fontsize=15 if slide else 9.5,
            ncol=1,
        )

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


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
    parser.add_argument(
        "--slide",
        action="store_true",
        help="Use slide-presentation styling (no title, #282828 text, 24pt/18pt fonts, slide palette)",
    )
    parser.add_argument(
        "--only-01a",
        action="store_true",
        help="Only generate 01a_distance_nrf_core3.png",
    )
    parser.add_argument(
        "--only-nrf-core3",
        action="store_true",
        help="Only generate *_nrf_core3.png plots (01a and 03a-06a)",
    )
    parser.add_argument(
        "--only-nrf-core4",
        action="store_true",
        help="Only generate *_nrf_core4.png plots (01c and 03e-06e)",
    )
    args = parser.parse_args()

    _setup_style(slide=args.slide)
    df = pd.read_csv(args.csv, low_memory=False)
    df_base = (
        df[~df["sweep_axis"].isin(["ics_full", "indel"])].copy()
        if "sweep_axis" in df.columns
        else df.copy()
    )

    # 1. Default condition (N=32, L=500, v=0.6, lba=1.0) across evolutionary distance D
    df_default = df_base[
        (df_base["num_taxa"] == 32)
        & (df_base["length"] == 500)
        & (np.isclose(df_base["nelsi_v"], 0.6))
        & (np.isclose(df_base["lba_ratio"], 1.0))
    ].copy()

    if not args.only_nrf_core4:
        _plot_sweep_errorbar(
            df_default,
            x_col="distance",
            x_label="Evolutionary Distance (\U0001d437, substitutions/site)" if args.slide else "Evolutionary Distance (D, substitutions/site)",
            title="Evolutionary Distance vs nRF (Core 3 Methods; N=32, L=500, v=0.6, LBA=1x)",
            pipelines=CORE3_PIPELINES,
            out_path=args.outdir / "01a_distance_nrf_core3.png",
            slide=args.slide,
        )
    if args.only_01a:
        print(f"Saved {args.outdir / '01a_distance_nrf_core3.png'}")
        return

    if not args.only_nrf_core3:
        _plot_sweep_errorbar(
            df_default,
            x_col="distance",
            x_label="Evolutionary Distance (\U0001d437, substitutions/site)" if args.slide else "Evolutionary Distance (D, substitutions/site)",
            title="Evolutionary Distance vs nRF (Core 4 Methods; N=32, L=500, v=0.6, LBA=1x)",
            pipelines=CORE4_PIPELINES,
            out_path=args.outdir / "01c_distance_nrf_core4.png",
            slide=args.slide,
        )

    if not args.only_nrf_core3 and not args.only_nrf_core4:
        _plot_sweep_errorbar(
            df_default,
            x_col="distance",
            x_label="Evolutionary Distance (D, substitutions/site)",
            title="Evolutionary Distance vs nRF (All 11 Methods; N=32, L=500, v=0.6, LBA=1x)",
            pipelines=ALL_PIPELINES_ORDER,
            out_path=args.outdir / "01b_distance_nrf_all.png",
            slide=args.slide,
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
                df_base[np.isclose(df_base["distance"], dist_val) & (df_base["num_taxa"] == 32) & (df_base["length"] == 500) & np.isclose(df_base["nelsi_v"], 0.6)].copy(),
                "lba_ratio", "LBA Perturbation Ratio", f"LBA Ratio vs nRF at D={dist_val:g}",
                "N=32, L=500, v=0.6", lba_labels, 1.0, "Default", "best",
            ),
            (
                "04", "nelsi_v",
                df_base[np.isclose(df_base["distance"], dist_val) & (df_base["num_taxa"] == 32) & (df_base["length"] == 500) & np.isclose(df_base["lba_ratio"], 1.0)].copy(),
                "nelsi_v", "NELSI Autocorrelated Rate Variance (\U0001d708)" if args.slide else "NELSI Autocorrelated Rate Variance (ν)", f"NELSI ν vs nRF at D={dist_val:g}",
                "N=32, L=500, LBA=1x", None, 0.0, "ν=0", "best",
            ),
            (
                "05", "length",
                df_base[np.isclose(df_base["distance"], dist_val) & (df_base["num_taxa"] == 32) & np.isclose(df_base["nelsi_v"], 0.6) & np.isclose(df_base["lba_ratio"], 1.0)].copy(),
                "length", "Sequence Length (\U0001d43f, amino acids)" if args.slide else "Sequence Length (L, amino acids)", f"Sequence Length vs nRF at D={dist_val:g}",
                "N=32, v=0.6, LBA=1x", None, 300.0, "L=300", "lower left",
            ),
            (
                "06", "taxa",
                df_base[np.isclose(df_base["distance"], dist_val) & (df_base["length"] == 500) & np.isclose(df_base["nelsi_v"], 0.6) & np.isclose(df_base["lba_ratio"], 1.0)].copy(),
                "num_taxa", "Number of Taxa (\U0001d441)" if args.slide else "Number of Taxa (N)", f"Taxa Count vs nRF at D={dist_val:g}",
                "L=500, v=0.6, LBA=1x", None, 16.0, "N=16", "best",
            ),
        ]
        for prefix, slug, sub_df, x_col, x_label, title_base, cond_str, tick_lbls, default_x, norm_lbl, leg_loc in sweep_specs:
            method_groups = [
                ("core3", "a", "c", CORE3_PIPELINES, "Core 3 Methods"),
                ("all", "b", "d", ALL_PIPELINES_ORDER, "All 11 Methods"),
                ("core4", "e", "f", CORE4_PIPELINES, "Core 4 Methods"),
            ]
            for suffix, tag_raw, tag_norm, pipes, grp_lbl in method_groups:
                if args.only_nrf_core3 and suffix != "core3":
                    continue
                if args.only_nrf_core4 and suffix != "core4":
                    continue
                _plot_sweep_errorbar(
                    sub_df, x_col=x_col, x_label=x_label,
                    title=f"{title_base} ({grp_lbl}; {cond_str})",
                    pipelines=pipes, out_path=args.outdir / f"{prefix}{tag_raw}_{slug}_{dist_tag}_nrf_{suffix}.png",
                    x_tick_labels=tick_lbls, slide=args.slide, legend_loc=leg_loc,
                )
                if not args.only_nrf_core3 and not args.only_nrf_core4:
                    _plot_sweep_errorbar(
                        sub_df, x_col=x_col, x_label=x_label,
                        title=f"{title_base} [{norm_lbl}=1.0] ({grp_lbl}; {cond_str})",
                        pipelines=pipes, out_path=args.outdir / f"{prefix}{tag_norm}_{slug}_{dist_tag}_nrf_norm_{suffix}.png",
                        x_tick_labels=tick_lbls, normalize_to_x=default_x, norm_label=norm_lbl,
                        slide=args.slide, legend_loc=leg_loc,
                    )

    if "condition_id" in df.columns:
        df_indel005 = df[df["condition_id"] == "indel_N32_L500_v06_lba1_indel005"].copy()
        if not df_indel005.empty:
            if not args.only_nrf_core4:
                _plot_sweep_errorbar(
                    df_indel005,
                    x_col="distance",
                    x_label="Evolutionary Distance (\U0001d437, substitutions/site)" if args.slide else "Evolutionary Distance (D, substitutions/site)",
                    title="Evolutionary Distance vs nRF (Core 3 Methods; indel=0.05)",
                    pipelines=CORE3_PIPELINES,
                    out_path=args.outdir / "01a_distance_indel005_nrf_core3.png",
                    slide=args.slide,
                )
            if not args.only_nrf_core3:
                _plot_sweep_errorbar(
                    df_indel005,
                    x_col="distance",
                    x_label="Evolutionary Distance (\U0001d437, substitutions/site)" if args.slide else "Evolutionary Distance (D, substitutions/site)",
                    title="Evolutionary Distance vs nRF (Core 4 Methods; indel=0.05)",
                    pipelines=CORE4_PIPELINES,
                    out_path=args.outdir / "01c_distance_indel005_nrf_core4.png",
                    slide=args.slide,
                )

        df_ics010 = df[df["condition_id"] == "ics_full_N32_L500_v06_lba1"].copy()
        if not df_ics010.empty and not df_default.empty:
            if not args.only_nrf_core4:
                _plot_distance_model_comparison(
                    df_solid=df_default,
                    df_dotted=df_ics010,
                    solid_tag="WAG",
                    dotted_tag="ICS",
                    out_path=args.outdir / "01a_distance_ics_full_vs_wag_indel010_nrf_core3.png",
                    pipelines=CORE3_PIPELINES,
                    slide=args.slide,
                )
            if not args.only_nrf_core3:
                _plot_distance_model_comparison(
                    df_solid=df_default,
                    df_dotted=df_ics010,
                    solid_tag="WAG",
                    dotted_tag="ICS",
                    out_path=args.outdir / "01c_distance_ics_full_vs_wag_indel010_nrf_core4.png",
                    pipelines=CORE4_PIPELINES,
                    slide=args.slide,
                )

        df_ics005 = df[df["condition_id"] == "ics_full_N32_L500_v06_lba1_indel005"].copy()
        if not df_ics005.empty and not df_indel005.empty:
            if not args.only_nrf_core4:
                _plot_distance_model_comparison(
                    df_solid=df_indel005,
                    df_dotted=df_ics005,
                    solid_tag="WAG",
                    dotted_tag="ICS",
                    out_path=args.outdir / "01a_distance_ics_full_vs_wag_indel005_nrf_core3.png",
                    pipelines=CORE3_PIPELINES,
                    slide=args.slide,
                )
            if not args.only_nrf_core3:
                _plot_distance_model_comparison(
                    df_solid=df_indel005,
                    df_dotted=df_ics005,
                    solid_tag="WAG",
                    dotted_tag="ICS",
                    out_path=args.outdir / "01c_distance_ics_full_vs_wag_indel005_nrf_core4.png",
                    pipelines=CORE4_PIPELINES,
                    slide=args.slide,
                )

    if not args.only_nrf_core3 and not args.only_nrf_core4:
        print("Win rates summary:")
        print(win_df.to_string(index=False))
    print(f"\nAll plots saved under {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
