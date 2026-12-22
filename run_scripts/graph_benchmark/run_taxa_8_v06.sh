#!/bin/bash
#BSUB -J gb_taxa_8_v06
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 24:00
#BSUB -o logs/graph_benchmark/taxa_8_v06_bsub.out
#BSUB -e logs/graph_benchmark/taxa_8_v06_bsub.err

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

mkdir -p logs/graph_benchmark results/graph_benchmark
export NXF_OPTS="-Xms2g -Xmx12g"

outdir="${REPO_ROOT}/results/graph_benchmark/taxa_N8_L500_v06_lba1"
launchdir="${REPO_ROOT}/work/gb_taxa_N8"

mkdir -p "${outdir}" "${launchdir}"
echo "=== Running Taxa Sweep: N=8 (L=500, v=0.6, LBA=1.0, MAFFT L-INS-i, FastME NNI+SPR no -q) ==="
(
    cd "${launchdir}"
    nextflow run "${REPO_ROOT}/main.nf" \
        -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
        -work-dir "${launchdir}/work" \
        -profile supercomputer \
        --taxa 8 \
        --chunk_size 20 \
        --mafft_args "--localpair --maxiterate 1000" \
        --outdir "${outdir}" \
        -resume
) > "${REPO_ROOT}/logs/graph_benchmark/taxa_N8.log" 2>&1

echo "=== Taxa Sweep (N=8, v=0.6) completed ==="
