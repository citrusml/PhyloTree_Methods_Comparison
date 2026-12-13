#!/bin/bash
#BSUB -J gb_nelsi_v00_fixed
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/nelsi_v00_fixed_root_bsub.out
#BSUB -e logs/graph_benchmark/nelsi_v00_fixed_root_bsub.err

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

OUTDIR="${REPO_ROOT}/results/graph_benchmark/nelsi_fixed_root_N32_L500_v00_lba1"
LAUNCHDIR="${REPO_ROOT}/work/gb_nelsi_fixed_root_v00"

mkdir -p logs/graph_benchmark "${OUTDIR}" "${LAUNCHDIR}"
export NXF_OPTS="-Xms2g -Xmx12g"

echo "=== Running NELSI Fixed-Root v=0.0 (N=32, L=500, LBA=1.0) ==="
(
    cd "${LAUNCHDIR}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
        -work-dir "${LAUNCHDIR}/work" \
        -profile supercomputer \
        --tree_model nelsi_kishino_fixed_root \
        --nelsi_v 0.0 \
        --outdir "${OUTDIR}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/nelsi_fixed_root_v00.log" 2>&1

echo "=== NELSI Fixed-Root v=0.0 completed ==="
