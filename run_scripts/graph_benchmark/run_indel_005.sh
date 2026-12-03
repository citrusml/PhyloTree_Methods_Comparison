#!/bin/bash
#BSUB -J gb_indel_005
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/indel_005_bsub.out
#BSUB -e logs/graph_benchmark/indel_005_bsub.err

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

OUTDIR="${REPO_ROOT}/results/graph_benchmark/indel_N32_L500_v06_lba1_indel005"
LAUNCHDIR="${REPO_ROOT}/work/gb_indel_005"

mkdir -p logs/graph_benchmark "${OUTDIR}" "${LAUNCHDIR}"
export NXF_OPTS="-Xms2g -Xmx12g"

echo "=== Running Graph Benchmark Indel=0.05 (N=32, L=500, v=0.6, LBA=1.0, insert=0.05, delete=0.05) ==="
(
    cd "${LAUNCHDIR}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
        -work-dir "${LAUNCHDIR}/work" \
        -profile supercomputer \
        --insert_rate 0.05 \
        --delete_rate 0.05 \
        --outdir "${OUTDIR}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/indel_005.log" 2>&1

echo "=== Indel=0.05 simulation completed ==="
