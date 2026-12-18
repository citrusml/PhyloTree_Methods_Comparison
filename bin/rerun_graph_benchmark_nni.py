#!/usr/bin/env python3
"""
Batch re-runner for FastME NNI(+SPR) refinement without `-q` on saved
graph_benchmark PHYLIP distance matrices and starting NJ trees.

For each condition directory under `--results_dir` containing both
`benchmark_summary.csv` and `replications/`, this script:
1. Backs up `benchmark_summary.csv` once (default suffix `.bak_with_q`).
2. Re-runs `run_fastme_nni` (no `-q`, `-n<type>`, optional `-s`) on each
   existing `*+NJ+NNI` / `*+NJ+NNI+SPR` entry using saved
   `replications/D{dist}_L{len}_rep{rep}/{prefix}_matrix.phylip` and
   `{prefix}_nj.nwk`.
3. Backs up existing `{prefix}_nj_nni.nwk` once before overwriting.
4. Re-evaluates the updated tree with `bin/evaluate_trees.py` and updates
   only the tree-metric columns of the matching row in `benchmark_summary.csv`,
   preserving auxiliary columns (`ics_prop`, `sp_score`, `sss_*`, etc.).
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)

from run_nj_nni import run_fastme_nni  # noqa: E402

PIPELINE_TO_PREFIX: Dict[str, str] = {
    "PWA+NJ+NNI": "pwa",
    "PWA+NJ+NNI+SPR": "pwa",
    "PWA_LOCAL+NJ+NNI": "pwa_local",
    "PWA_LOCAL+NJ+NNI+SPR": "pwa_local",
    "MMSEQS+NJ+NNI": "mmseqs",
    "MMSEQS+NJ+NNI+SPR": "mmseqs",
    "MSA+NJ+NNI": "msa",
    "MSA+NJ+NNI+SPR": "msa",
    "TRUE_PWA+NJ+NNI": "true_pwa",
    "TRUE_MSA+NJ+NNI": "true_msa",
}


def find_condition_dirs(
    results_dir: Path,
    conds: Optional[List[str]] = None,
) -> List[Path]:
    """
    Discover condition directories containing `benchmark_summary.csv`.

    Parameters
    ----------
    results_dir : Path
        Root directory containing graph_benchmark condition subdirectories.
    conds : Optional[List[str]], optional
        Optional list of condition directory names to include.

    Returns
    -------
    List[Path]
        Sorted list of matching condition directory paths.
    """
    if not results_dir.is_dir():
        return []
    wanted = set(conds) if conds else None
    found: List[Path] = []
    for entry in sorted(results_dir.iterdir()):
        if not entry.is_dir():
            continue
        if wanted is not None and entry.name not in wanted:
            continue
        if (entry / "benchmark_summary.csv").is_file():
            found.append(entry)
    return found


def format_rep_dirname(dist: str, length: str, replicate: str) -> str:
    """
    Construct the expected replication subdirectory name `D{d}_L{L}_rep{r}`.

    Parameters
    ----------
    dist : str
        Distance string from `benchmark_summary.csv` (unit: substitutions/site).
    length : str
        Initial sequence length string (unit: aa).
    replicate : str
        Replicate index string (unitless).

    Returns
    -------
    str
        Subdirectory name under `replications/`.
    """
    len_str = str(int(float(length)))
    rep_str = str(int(float(replicate)))
    return f"D{dist}_L{len_str}_rep{rep_str}"


def _locate_rep_dir(replications_dir: Path, dist: str, length: str, replicate: str) -> Optional[Path]:
    """
    Locate a replication directory, tolerating float formatting differences in `dist`.

    Parameters
    ----------
    replications_dir : Path
        Path to `<condition>/replications`.
    dist : str
        Distance string from CSV (unit: substitutions/site).
    length : str
        Length string from CSV (unit: aa).
    replicate : str
        Replicate index string from CSV (unitless).

    Returns
    -------
    Optional[Path]
        Existing replication directory path, or None if not found.
    """
    candidates = [
        format_rep_dirname(dist, length, replicate),
    ]
    try:
        d_float = float(dist)
        len_int = int(float(length))
        rep_int = int(float(replicate))
        candidates.extend([
            f"D{d_float:g}_L{len_int}_rep{rep_int}",
            f"D{d_float:.1f}_L{len_int}_rep{rep_int}",
            f"D{d_float:.2f}_L{len_int}_rep{rep_int}",
        ])
    except ValueError:
        pass

    seen = set()
    for name in candidates:
        if name in seen:
            continue
        seen.add(name)
        p = replications_dir / name
        if p.is_dir():
            return p
    return None


def _backup_once(path: Path, backup_suffix: str) -> Optional[Path]:
    """
    Create a backup copy of `path` with `backup_suffix` if it does not already exist.

    Parameters
    ----------
    path : Path
        Source file to back up.
    backup_suffix : str
        Suffix appended to the backup file name.

    Returns
    -------
    Optional[Path]
        Path to the backup file, or None if `path` does not exist.
    """
    if not path.is_file():
        return None
    bak = Path(f"{path}{backup_suffix}")
    if not bak.exists():
        shutil.copy2(path, bak)
    return bak


def _rerun_single_task(
    task: Tuple[int, str, str, str, str, str, str, str, str, str, str, bool, str],
) -> Tuple[int, Optional[Dict[str, str]], str, bool]:
    """
    Execute FastME NNI(+SPR) without `-q` and evaluate the resulting tree.

    Parameters
    ----------
    task : tuple
        (row_idx, rep_dir, prefix, pipeline, dist, length, alpha, replicate,
         eval_script, nni_type, use_spr, backup_suffix)

    Returns
    -------
    Tuple[int, Optional[Dict[str, str]], str, bool]
        (row_idx, evaluated_row_dict_or_None, status_message, tree_changed_flag)
    """
    (
        row_idx,
        rep_dir_str,
        prefix,
        pipeline,
        dist,
        length,
        alpha,
        replicate,
        eval_script,
        nni_type,
        use_spr,
        backup_suffix,
    ) = task
    rep_dir = Path(rep_dir_str)
    matrix_path = rep_dir / f"{prefix}_matrix.phylip"
    nj_tree_path = rep_dir / f"{prefix}_nj.nwk"
    true_tree_path = rep_dir / "true_tree.nwk"
    out_tree_path = rep_dir / f"{prefix}_nj_nni.nwk"

    if not matrix_path.is_file():
        return row_idx, None, f"missing matrix: {matrix_path}", False
    if not true_tree_path.is_file():
        return row_idx, None, f"missing true_tree: {true_tree_path}", False

    bak_tree = _backup_once(out_tree_path, backup_suffix)
    old_nwk = bak_tree.read_text(encoding="utf-8").strip() if bak_tree and bak_tree.is_file() else ""

    with tempfile.TemporaryDirectory() as tmp_dir:
        tmp_csv = os.path.join(tmp_dir, "eval.csv")
        try:
            run_fastme_nni(
                matrix_file=str(matrix_path),
                outtree_file=str(out_tree_path),
                nj_tree_file=str(nj_tree_path) if nj_tree_path.is_file() else None,
                nni_type=nni_type,
                use_spr=use_spr,
            )
            cmd = [
                sys.executable,
                eval_script,
                "--truetree", str(true_tree_path),
                "--esttree", str(out_tree_path),
                "--matrix", str(matrix_path),
                "--pipeline", pipeline,
                "--distance", str(dist),
                "--length", str(length),
                "--alpha", str(alpha),
                "--replicate", str(replicate),
                "--outcsv", tmp_csv,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                return row_idx, None, f"evaluate_trees failed: {res.stderr.strip()}", False

            with open(tmp_csv, newline="", encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
            if not rows:
                return row_idx, None, "evaluate_trees produced empty CSV", False

            new_nwk = out_tree_path.read_text(encoding="utf-8").strip()
            changed = bool(old_nwk and old_nwk != new_nwk)
            return row_idx, rows[0], "ok", changed
        except Exception as exc:
            return row_idx, None, f"error: {exc}", False


def process_condition(
    cond_dir: Path,
    workers: int,
    nni_type: str,
    use_spr: bool,
    backup_suffix: str,
    dry_run: bool,
) -> None:
    """
    Re-run FastME NNI(+SPR) without `-q` for one condition directory.

    Parameters
    ----------
    cond_dir : Path
        Condition directory containing `benchmark_summary.csv` and `replications/`.
    workers : int
        Number of worker processes for parallel execution.
    nni_type : str
        FastME NNI mode ('B' or 'O').
    use_spr : bool
        Enable FastME SPR (`-s`) if True.
    backup_suffix : str
        Backup suffix for original CSV and Newick files.
    dry_run : bool
        If True, report planned work without modifying any files.

    Returns
    -------
    None
    """
    csv_path = cond_dir / "benchmark_summary.csv"
    replications_dir = cond_dir / "replications"
    eval_script = os.path.join(_BIN_DIR, "evaluate_trees.py")

    if not replications_dir.is_dir():
        print(f"[SKIP] {cond_dir.name}: replications/ directory not found")
        return

    with csv_path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        all_rows = list(reader)

    tasks: List[Tuple[int, str, str, str, str, str, str, str, str, str, bool, str]] = []
    missing_dirs = 0
    old_nrfs: Dict[int, float] = {}

    for idx, row in enumerate(all_rows):
        pipe = row.get("pipeline", "")
        prefix = PIPELINE_TO_PREFIX.get(pipe)
        if prefix is None:
            continue
        dist = row.get("distance", "")
        length = row.get("length", "")
        alpha = row.get("alpha", "1.0")
        replicate = row.get("replicate", "")

        rep_dir = _locate_rep_dir(replications_dir, dist, length, replicate)
        if rep_dir is None:
            missing_dirs += 1
            continue

        try:
            old_nrfs[idx] = float(row.get("nrf_distance", "nan"))
        except ValueError:
            pass

        tasks.append((
            idx,
            str(rep_dir),
            prefix,
            pipe,
            dist,
            length,
            alpha,
            replicate,
            eval_script,
            nni_type,
            use_spr,
            backup_suffix,
        ))

    if dry_run:
        print(
            f"[DRY-RUN] {cond_dir.name}: {len(tasks)} NNI tasks queued "
            f"(missing_rep_dirs={missing_dirs}, total_rows={len(all_rows)})"
        )
        return

    if not tasks:
        print(f"[SKIP] {cond_dir.name}: no runnable NNI tasks (missing_rep_dirs={missing_dirs})")
        return

    _backup_once(csv_path, backup_suffix)

    ok_count = 0
    err_count = 0
    changed_count = 0
    nrf_before_vals: List[float] = []
    nrf_after_vals: List[float] = []

    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_rerun_single_task, t) for t in tasks]
        for fut in as_completed(futures):
            row_idx, eval_row, status, changed = fut.result()
            if eval_row is None:
                err_count += 1
                if err_count <= 5:
                    print(f"  [WARN] {cond_dir.name} row {row_idx}: {status}")
                continue
            ok_count += 1
            if changed:
                changed_count += 1

            target = all_rows[row_idx]
            for col, val in eval_row.items():
                if col in target:
                    target[col] = val

            if row_idx in old_nrfs:
                try:
                    new_nrf = float(eval_row.get("nrf_distance", "nan"))
                    if new_nrf == new_nrf and old_nrfs[row_idx] == old_nrfs[row_idx]:
                        nrf_before_vals.append(old_nrfs[row_idx])
                        nrf_after_vals.append(new_nrf)
                except ValueError:
                    pass

    # Write atomically to avoid corrupting benchmark_summary.csv on interruption
    fd, tmp_out = tempfile.mkstemp(prefix=".summary_tmp_", suffix=".csv", dir=str(cond_dir))
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_rows)
        os.replace(tmp_out, csv_path)
    except Exception:
        if os.path.exists(tmp_out):
            os.remove(tmp_out)
        raise

    if nrf_before_vals:
        mean_before = sum(nrf_before_vals) / len(nrf_before_vals)
        mean_after = sum(nrf_after_vals) / len(nrf_after_vals)
        nrf_msg = f"mean nRF {mean_before:.4f} -> {mean_after:.4f} (delta={mean_after - mean_before:+.4f})"
    else:
        nrf_msg = "mean nRF n/a"

    print(
        f"[DONE] {cond_dir.name}: ok={ok_count}, err={err_count}, missing_dirs={missing_dirs}, "
        f"tree_changed={changed_count}, {nrf_msg}"
    )


def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments.

    Returns
    -------
    argparse.Namespace
        Parsed CLI arguments.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Re-run FastME NNI(+SPR) without `-q` on saved graph_benchmark "
            "PHYLIP distance matrices and update benchmark_summary.csv."
        )
    )
    parser.add_argument(
        "--results_dir",
        default="results/graph_benchmark",
        help="Root directory containing graph_benchmark condition folders.",
    )
    parser.add_argument(
        "--conds",
        nargs="*",
        default=None,
        help="Optional subset of condition directory names to process.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of parallel worker processes (default: 4).",
    )
    parser.add_argument(
        "--nni_type",
        choices=["B", "O"],
        default="B",
        help="FastME NNI mode: B (BalME, default) or O (OLS).",
    )
    parser.add_argument(
        "--no-spr",
        action="store_true",
        help="Disable FastME SPR (-s); default keeps SPR enabled.",
    )
    parser.add_argument(
        "--backup_suffix",
        default=".bak_with_q",
        help="Suffix for one-time backups of CSV and Newick files (default: .bak_with_q).",
    )
    parser.add_argument(
        "--dry_run",
        action="store_true",
        help="Inspect discovered conditions and tasks without running FastME.",
    )
    return parser.parse_args()


def main() -> None:
    """
    CLI entry point for batch FastME NNI(+SPR) re-evaluation.

    Returns
    -------
    None
    """
    args = parse_args()
    results_dir = Path(args.results_dir)
    cond_dirs = find_condition_dirs(results_dir, args.conds)
    if not cond_dirs:
        print(f"No condition directories with benchmark_summary.csv found in {results_dir}")
        sys.exit(1)

    print(
        f"Found {len(cond_dirs)} condition(s) in {results_dir} "
        f"(workers={args.workers}, nni_type={args.nni_type}, spr={not args.no_spr}, "
        f"dry_run={args.dry_run})"
    )
    for cond_dir in cond_dirs:
        process_condition(
            cond_dir=cond_dir,
            workers=args.workers,
            nni_type=args.nni_type,
            use_spr=not args.no_spr,
            backup_suffix=args.backup_suffix,
            dry_run=args.dry_run,
        )


if __name__ == "__main__":
    main()
