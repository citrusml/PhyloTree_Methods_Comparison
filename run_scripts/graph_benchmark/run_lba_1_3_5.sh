#!/bin/bash
#BSUB -J gb_lba
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/lba_bsub.out
#BSUB -e logs/graph_benchmark/lba_bsub.err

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

run_lba() {
    local lba_val="$1"
    local lba_tag="$2"
    local outdir="${REPO_ROOT}/$3"
    local launchdir="${REPO_ROOT}/work/gb_lba_${lba_tag}"

    mkdir -p "${outdir}" "${launchdir}"
    echo "=== Running LBA Sweep: lba_ratio=${lba_val} (N=32, L=500, v=0.6) ==="
    (
        cd "${launchdir}"
        nextflow run "${REPO_ROOT}/main.nf" \
            -c "${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config" \
            -work-dir "${launchdir}/work" \
            -profile supercomputer \
            --lba_ratio "${lba_val}" \
            --outdir "${outdir}" \
            -resume
    ) > "${REPO_ROOT}/logs/graph_benchmark/lba_${lba_tag}.log" 2>&1
}

# LBA=1.0 (デフォルト点) は run_taxa_16_32_64.sh の default_N32_L500_v06_lba1 で実行済みのため省略
run_lba 3.0 "lba3" "results/graph_benchmark/lba_N32_L500_v06_lba3"
run_lba 5.0 "lba5" "results/graph_benchmark/lba_N32_L500_v06_lba5"

echo "=== LBA Sweep (3x, 5x; 1x via default) completed ==="
