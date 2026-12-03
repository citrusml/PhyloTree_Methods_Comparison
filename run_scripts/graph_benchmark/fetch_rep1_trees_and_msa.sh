#!/bin/bash
# Collect 1 replicate (rep1 by default) of MSA, true tree, and estimated trees
# from the supercomputer for each condition in results/graph_benchmark/.
#
# Usage:
#   bash run_scripts/graph_benchmark/fetch_rep1_trees_and_msa.sh
#   REP_ID=1 REMOTE_HOST=citrusml2004@mafftweb bash run_scripts/graph_benchmark/fetch_rep1_trees_and_msa.sh
#   bash run_scripts/graph_benchmark/fetch_rep1_trees_and_msa.sh --tar   # Single-connection tar-over-ssh (fast)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

REMOTE_HOST="${REMOTE_HOST:-citrusml2004@mafftweb}"
REMOTE_REPO="${REMOTE_REPO:-/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison}"
REP_ID="${REP_ID:-1}"
LOCAL_OUT_BASE="${LOCAL_OUT_BASE:-${REPO_ROOT}/graph/rep${REP_ID}_samples}"

USE_TAR=false
INCLUDE_ALL=false
for arg in "$@"; do
    case "$arg" in
        --tar) USE_TAR=true ;;
        --all) INCLUDE_ALL=true ;;
        -h|--help)
            echo "Usage: $0 [--tar] [--all]"
            echo "  --tar  Transfer via single ssh+tar stream (avoids multiple scp connections)"
            echo "  --all  Include .phylip distance matrices and .json metadata (default: .nwk and .fasta only)"
            echo "Env vars: REMOTE_HOST, REMOTE_REPO, REP_ID (default: 1), LOCAL_OUT_BASE"
            exit 0
            ;;
    esac
done

# Condition -> sequence length mapping
CONDITIONS=(
    "default_N32_L500_v06_lba1:500"
    "lba_N32_L500_v06_lba3:500"
    "lba_N32_L500_v06_lba5:500"
    "length_N32_L300_v06_lba1:300"
    "length_N32_L1000_v06_lba1:1000"
    "length_N32_L1500_v06_lba1:1500"
    "nelsi_N32_L500_v00_lba1:500"
    "nelsi_N32_L500_v03_lba1:500"
    "nelsi_N32_L500_v10_lba1:500"
    "taxa_N16_L500_v06_lba1:500"
    "taxa_N64_L500_v06_lba1:500"
)
DISTANCES=(0.1 0.2 0.5 1.0 1.5 2.0 3.0)

mkdir -p "${LOCAL_OUT_BASE}"

if [ "${USE_TAR}" = true ]; then
    echo "=== Fetching rep${REP_ID} via ssh+tar from ${REMOTE_HOST}:${REMOTE_REPO} ==="
    # Build relative paths under results/graph_benchmark
    PATHS_LIST=""
    for entry in "${CONDITIONS[@]}"; do
        cond="${entry%%:*}"
        len="${entry##*:}"
        for dist in "${DISTANCES[@]}"; do
            if [ "${INCLUDE_ALL}" = true ]; then
                PATHS_LIST="${PATHS_LIST} ${cond}/replications/D${dist}_L${len}_rep${REP_ID}"
            else
                PATHS_LIST="${PATHS_LIST} ${cond}/replications/D${dist}_L${len}_rep${REP_ID}/*.nwk ${cond}/replications/D${dist}_L${len}_rep${REP_ID}/*.fasta"
            fi
        done
    done
    ssh "${REMOTE_HOST}" "cd '${REMOTE_REPO}/results/graph_benchmark' && tar cf - ${PATHS_LIST} 2>/dev/null" | tar xf - -C "${LOCAL_OUT_BASE}"
    echo "Done! Extracted to ${LOCAL_OUT_BASE}"
    exit 0
fi

echo "=== Fetching rep${REP_ID} via scp from ${REMOTE_HOST}:${REMOTE_REPO} ==="
for entry in "${CONDITIONS[@]}"; do
    cond="${entry%%:*}"
    len="${entry##*:}"
    echo "--- Condition: ${cond} (L=${len}) ---"
    for dist in "${DISTANCES[@]}"; do
        rep_dir="D${dist}_L${len}_rep${REP_ID}"
        local_dir="${LOCAL_OUT_BASE}/${cond}/${rep_dir}"
        remote_dir="${REMOTE_HOST}:${REMOTE_REPO}/results/graph_benchmark/${cond}/replications/${rep_dir}"
        mkdir -p "${local_dir}"

        if [ "${INCLUDE_ALL}" = true ]; then
            scp -r "${remote_dir}/"* "${local_dir}/" || echo "[WARN] Missing: ${cond}/${rep_dir}"
        else
            scp "${remote_dir}/"*.nwk "${remote_dir}/"*.fasta "${local_dir}/" || echo "[WARN] Missing: ${cond}/${rep_dir}"
        fi
    done
done

echo "=== Completed! Saved under ${LOCAL_OUT_BASE} ==="
