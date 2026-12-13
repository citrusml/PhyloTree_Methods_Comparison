#!/bin/bash
#BSUB -J gb_nelsi_v_fixed
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/nelsi_v_fixed_root_bsub.out
#BSUB -e logs/graph_benchmark/nelsi_v_fixed_root_bsub.err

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

run_nelsi_v_fixed() {
    local v_val="$1"
    local v_tag="$2"
    local outdir="${REPO_ROOT}/results/graph_benchmark/nelsi_fixed_root_N32_L500_${v_tag}_lba1"
    local launchdir="${REPO_ROOT}/work/gb_nelsi_fixed_root_${v_tag}"

    mkdir -p "${outdir}" "${launchdir}"
    echo "=== Running NELSI Fixed-Root v Sweep: v=${v_val} (N=32, L=500, LBA=1.0) ==="
    (
        cd "${launchdir}"
        nextflow run "${REPO_ROOT}/main.nf" \
            -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
            -work-dir "${launchdir}/work" \
            -profile supercomputer \
            --tree_model nelsi_kishino_fixed_root \
            --nelsi_v "${v_val}" \
            --outdir "${outdir}" \
            -resume
    ) > "${REPO_ROOT}/logs/graph_benchmark/nelsi_fixed_root_${v_tag}.log" 2>&1
}

run_nelsi_v_fixed 0.0 "v00"
run_nelsi_v_fixed 0.3 "v03"
run_nelsi_v_fixed 0.6 "v06"
run_nelsi_v_fixed 1.0 "v10"
run_nelsi_v_fixed 1.5 "v15"
run_nelsi_v_fixed 2.0 "v20"

echo "=== NELSI Fixed-Root v Sweep (0.0, 0.3, 0.6, 1.0, 1.5, 2.0) completed ==="
