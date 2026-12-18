#!/bin/bash
# Fetch all updated benchmark_summary.csv files under results/graph_benchmark/
# from the supercomputer to local in a single SSH connection (excluding heavy replications/).
#
# Usage:
#   bash run_scripts/graph_benchmark/fetch_benchmark_summaries.sh
#   bash run_scripts/graph_benchmark/fetch_benchmark_summaries.sh --with-bak
#   bash run_scripts/graph_benchmark/fetch_benchmark_summaries.sh --dry-run
#   bash run_scripts/graph_benchmark/fetch_benchmark_summaries.sh --conds default_N32_L500_v06_lba1 taxa_N128_L500_v06_lba1

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

REMOTE_HOST="${REMOTE_HOST:-citrusml2004@mafftweb}"
REMOTE_REPO="${REMOTE_REPO:-/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison}"

WITH_BAK=false
DRY_RUN=false
CONDS=()

while [ $# -gt 0 ]; do
    case "$1" in
        --with-bak)
            WITH_BAK=true
            shift
            ;;
        --dry-run)
            DRY_RUN=true
            shift
            ;;
        --conds)
            shift
            while [ $# -gt 0 ] && [[ "$1" != --* ]]; do
                CONDS+=("$1")
                shift
            done
            ;;
        -h|--help)
            echo "Usage: $0 [--with-bak] [--dry-run] [--conds <cond1> <cond2> ...]"
            echo "  --with-bak  Also fetch benchmark_summary.csv.bak_with_q if present"
            echo "  --dry-run   List matching remote CSVs without downloading"
            echo "  --conds     Fetch only specified condition directory names"
            echo "Env vars: REMOTE_HOST (default: citrusml2004@mafftweb), REMOTE_REPO"
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            exit 1
            ;;
    esac
done

mkdir -p "${REPO_ROOT}/results/graph_benchmark"

if [ ${#CONDS[@]} -gt 0 ]; then
    COND_ARGS=$(printf "'%s' " "${CONDS[@]}")
else
    COND_ARGS=""
fi

REMOTE_FIND_CMD="cd '${REMOTE_REPO}' && { "
if [ -n "${COND_ARGS}" ]; then
    REMOTE_FIND_CMD+="for c in ${COND_ARGS}; do "
    REMOTE_FIND_CMD+="[ -f \"results/graph_benchmark/\${c}/benchmark_summary.csv\" ] && echo \"results/graph_benchmark/\${c}/benchmark_summary.csv\"; "
    if [ "${WITH_BAK}" = true ]; then
        REMOTE_FIND_CMD+="[ -f \"results/graph_benchmark/\${c}/benchmark_summary.csv.bak_with_q\" ] && echo \"results/graph_benchmark/\${c}/benchmark_summary.csv.bak_with_q\"; "
    fi
    REMOTE_FIND_CMD+="done; "
else
    REMOTE_FIND_CMD+="ls -1 results/graph_benchmark/*/benchmark_summary.csv 2>/dev/null || true; "
    if [ "${WITH_BAK}" = true ]; then
        REMOTE_FIND_CMD+="ls -1 results/graph_benchmark/*/benchmark_summary.csv.bak_with_q 2>/dev/null || true; "
    fi
fi
REMOTE_FIND_CMD+="}"

if [ "${DRY_RUN}" = true ]; then
    echo "=== Dry-run: listing files on ${REMOTE_HOST}:${REMOTE_REPO} ==="
    ssh "${REMOTE_HOST}" "${REMOTE_FIND_CMD}"
    exit 0
fi

echo "=== Fetching benchmark_summary.csv files from ${REMOTE_HOST}:${REMOTE_REPO} ==="
ssh "${REMOTE_HOST}" "${REMOTE_FIND_CMD} | tar -cf - -T -" | tar -xvf - -C "${REPO_ROOT}"
echo "=== Done: updated files in ${REPO_ROOT}/results/graph_benchmark/ ==="
