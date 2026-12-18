#!/bin/bash
#BSUB -J gb_rerun_nni_noq
#BSUB -q mafft
#BSUB -n 8
#BSUB -M 32GB
#BSUB -W 48:00
#BSUB -o logs/graph_benchmark/rerun_nni_noq_bsub.out
#BSUB -e logs/graph_benchmark/rerun_nni_noq_bsub.err

set -euo pipefail

export PATH="$HOME/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phylomethod_env
export PATH="$CONDA_PREFIX/bin:$HOME/bin:$PATH"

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

mkdir -p logs/graph_benchmark

WORKERS="${LSB_DJOB_NUMPROC:-8}"
echo "=== Rerunning graph_benchmark FastME NNI+SPR without -q (workers=${WORKERS}) ==="
python3 "${REPO_ROOT}/bin/rerun_graph_benchmark_nni.py" \
    --results_dir "${REPO_ROOT}/results/graph_benchmark" \
    --workers "${WORKERS}" \
    "$@"
echo "=== Done ==="
