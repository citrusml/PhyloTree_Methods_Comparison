#!/bin/bash
#BSUB -J gb_ics_wag_all
#BSUB -q mafft
#BSUB -n 2
#BSUB -R "span[hosts=1]"
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/ics_wag_full_all_bsub.out
#BSUB -e logs/graph_benchmark/ics_wag_full_all_bsub.err

set -euo pipefail

export PATH="$HOME/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phylomethod_env
export PATH="$CONDA_PREFIX/bin:$HOME/bin:$PATH"
export NELSI_RSCRIPT="${MAMBA_ROOT_PREFIX:-$HOME/.micromamba}/envs/nelsi_env/bin/Rscript"

if [ -n "${LS_SUBCWD:-}" ] && [ -f "${LS_SUBCWD}/main.nf" ]; then
    REPO_ROOT="${LS_SUBCWD}"
elif [ -f "/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison/main.nf" ]; then
    REPO_ROOT="/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison"
elif [ -f "${HOME}/PhyloTree_Methods_Comparison/main.nf" ]; then
    REPO_ROOT="${HOME}/PhyloTree_Methods_Comparison"
else
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
fi
cd "${REPO_ROOT}"

ICS_WAG_MODEL="${REPO_ROOT}/models/ics_wag_model.nex"
if [ ! -f "${ICS_WAG_MODEL}" ]; then
    echo "=== Generating WAG-based ICS NEXUS model file: ${ICS_WAG_MODEL} ==="
    python3 "${REPO_ROOT}/bin/generate_ics_model.py" \
        --base_model WAG \
        --out "${ICS_WAG_MODEL}"
fi

mkdir -p logs/graph_benchmark
export NXF_OPTS="-Xms2g -Xmx12g"

# 1. WAG-ICS Full Default (N=32, L=500, v=0.6, LBA=1.0, insert=0.10, delete=0.10)
OUTDIR_010="${REPO_ROOT}/results/graph_benchmark/ics_wag_full_N32_L500_v06_lba1"
LAUNCHDIR_010="${REPO_ROOT}/work/gb_ics_wag_full_default"
mkdir -p "${OUTDIR_010}" "${LAUNCHDIR_010}"

echo "=== [1/2] Running Graph Benchmark WAG-ICS Full Default (indel=0.10) ==="
(
    cd "${LAUNCHDIR_010}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/ics_full.config" \
        -work-dir "${LAUNCHDIR_010}/work" \
        -profile supercomputer \
        --ics_model_file "${ICS_WAG_MODEL}" \
        --outdir "${OUTDIR_010}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/ics_wag_full_default.log" 2>&1
echo "=== [1/2] WAG-ICS Full Default (indel=0.10) completed ==="

# 2. WAG-ICS Full Indel=0.05 (N=32, L=500, v=0.6, LBA=1.0, insert=0.05, delete=0.05)
OUTDIR_005="${REPO_ROOT}/results/graph_benchmark/ics_wag_full_N32_L500_v06_lba1_indel005"
LAUNCHDIR_005="${REPO_ROOT}/work/gb_ics_wag_full_indel005"
mkdir -p "${OUTDIR_005}" "${LAUNCHDIR_005}"

echo "=== [2/2] Running Graph Benchmark WAG-ICS Full Indel=0.05 ==="
(
    cd "${LAUNCHDIR_005}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/ics_full.config" \
        -work-dir "${LAUNCHDIR_005}/work" \
        -profile supercomputer \
        --ics_model_file "${ICS_WAG_MODEL}" \
        --insert_rate 0.05 \
        --delete_rate 0.05 \
        --outdir "${OUTDIR_005}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/ics_wag_full_indel005.log" 2>&1
echo "=== [2/2] WAG-ICS Full Indel=0.05 completed ==="
