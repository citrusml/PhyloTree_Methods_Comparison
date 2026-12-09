#!/bin/bash
#BSUB -J gb_alpha
#BSUB -q mafft
#BSUB -n 4
#BSUB -R "span[hosts=1]"
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/alpha_bsub.out
#BSUB -e logs/graph_benchmark/alpha_bsub.err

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

run_alpha() {
    local alpha_val="$1"
    local alpha_tag="$2"
    local outdir="${REPO_ROOT}/$3"
    local launchdir="${REPO_ROOT}/work/gb_alpha_${alpha_tag}"

    mkdir -p "${outdir}" "${launchdir}"
    echo "=== Running Alpha Sweep: alpha=${alpha_val} (N=32, L=500, v=0.6, LBA=1.0) ==="
    (
        cd "${launchdir}"
        nextflow run "${REPO_ROOT}/main.nf" \
            -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
            -work-dir "${launchdir}/work" \
            -profile supercomputer \
            --alpha "${alpha_val}" \
            --outdir "${outdir}" \
            -resume
    ) > "${REPO_ROOT}/logs/graph_benchmark/alpha_${alpha_tag}.log" 2>&1
}

run_alpha 0.25 "a025" "results/graph_benchmark/alpha_N32_L500_a025_v06_lba1"
run_alpha 0.5  "a050" "results/graph_benchmark/alpha_N32_L500_a050_v06_lba1"
# alpha=1.0 (デフォルト点) は default_N32_L500_v06_lba1 で実行済みのため省略
run_alpha 2.0  "a200" "results/graph_benchmark/alpha_N32_L500_a200_v06_lba1"
run_alpha 4.0  "a400" "results/graph_benchmark/alpha_N32_L500_a400_v06_lba1"
run_alpha 8.0  "a800" "results/graph_benchmark/alpha_N32_L500_a800_v06_lba1"

echo "=== Alpha Sweep (0.25, 0.5, 2.0, 4.0, 8.0; alpha=1.0 via default) completed ==="
