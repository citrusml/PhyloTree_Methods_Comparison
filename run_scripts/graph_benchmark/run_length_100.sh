#!/bin/bash
#BSUB -J gb_length_L100
#BSUB -q mafft
#BSUB -m "mafftsrv0 mafftsrv1 mafftsrv2"
#BSUB -n 2
#BSUB -R "span[hosts=1]"
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/length_L100_bsub.out
#BSUB -e logs/graph_benchmark/length_L100_bsub.err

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

OUTDIR="${REPO_ROOT}/results/graph_benchmark/length_N32_L100_v06_lba1"
LAUNCHDIR="${REPO_ROOT}/work/gb_length_L100"

mkdir -p logs/graph_benchmark "${OUTDIR}" "${LAUNCHDIR}"
export NXF_OPTS="-Xms2g -Xmx12g"

echo "=== Running Length Sweep: L=100, D=[0.5, 1.0, 1.5] (N=32, v=0.6, LBA=1.0) ==="
(
    cd "${LAUNCHDIR}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/length_L100_D05_10_15.config" \
        -work-dir "${LAUNCHDIR}/work" \
        -profile supercomputer \
        --outdir "${OUTDIR}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/length_L100.log" 2>&1

echo "=== Length L=100 simulation completed ==="
