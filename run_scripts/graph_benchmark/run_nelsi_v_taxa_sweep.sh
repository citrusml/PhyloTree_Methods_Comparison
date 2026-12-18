#!/bin/bash
#BSUB -J gb_nelsi_v_taxa
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 72:00
#BSUB -o logs/graph_benchmark/nelsi_v_taxa_bsub.out
#BSUB -e logs/graph_benchmark/nelsi_v_taxa_bsub.err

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
# 3つの nu (v00, v03, v10) を同時並列起動するため、1 JVM あたりの上限を抑える (3 x 3GB = 9GB <= 16GB)
export NXF_OPTS="-Xms512m -Xmx3g"

# Note:
# - N=32 (nelsi_N32_L500_v{00,03,10}_lba1) already exists and its NNI+SPR is
#   updated by run_rerun_nni_noq.sh. Keeping N=32 skipped by default avoids
#   any directory collision when running concurrently with run_rerun_nni_noq.sh.
# - Set TAXA_LIST="8 16 32 64 128" if you explicitly want to include N=32.
TAXA_LIST="${TAXA_LIST:-8 16 64 128}"
NU_SPECS=("0.0:v00" "0.3:v03" "1.0:v10")

run_condition() {
    local v_val="$1"
    local v_tag="$2"
    local n_taxa="$3"
    local cfg chunk
    if [ "${n_taxa}" -ge 128 ]; then
        cfg="${REPO_ROOT}/next_configs/graph_benchmark/large_taxa_128_256.config"
        chunk=2
    elif [ "${n_taxa}" -ge 64 ]; then
        cfg="${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config"
        chunk=10
    else
        cfg="${REPO_ROOT}/next_configs/graph_benchmark/base_small_medium.config"
        chunk=20
    fi

    local outdir="${REPO_ROOT}/results/graph_benchmark/nelsi_N${n_taxa}_L500_${v_tag}_lba1"
    local launchdir="${REPO_ROOT}/work/gb_nelsi_${v_tag}_N${n_taxa}"
    local dist_cfg="${launchdir}/distances_override.config"

    mkdir -p "${outdir}" "${launchdir}"
    printf 'params.distances = [0.5, 1.0, 1.5]\n' > "${dist_cfg}"
    echo "=== Running NELSI v=${v_val}, N=${n_taxa} (D=[0.5,1.0,1.5], L=500, LBA=1.0, MAFFT L-INS-i, FastME NNI+SPR no -q) ==="
    (
        cd "${launchdir}"
        nextflow run "${REPO_ROOT}/main.nf" \
            -c "${cfg}" \
            -c "${dist_cfg}" \
            -work-dir "${launchdir}/work" \
            -profile supercomputer \
            --nelsi_v "${v_val}" \
            --taxa "${n_taxa}" \
            --chunk_size "${chunk}" \
            --mafft_args "--localpair --maxiterate 1000" \
            --outdir "${outdir}" \
            -resume
    ) > "${REPO_ROOT}/logs/graph_benchmark/nelsi_${v_tag}_N${n_taxa}.log" 2>&1
}

run_nu_series() {
    local v_val="$1"
    local v_tag="$2"
    for n_taxa in ${TAXA_LIST}; do
        run_condition "${v_val}" "${v_tag}" "${n_taxa}"
    done
}

pids=()
for spec in "${NU_SPECS[@]}"; do
    IFS=":" read -r v_val v_tag <<< "${spec}"
    run_nu_series "${v_val}" "${v_tag}" &
    pids+=($!)
done

fail=0
for pid in "${pids[@]}"; do
    if ! wait "${pid}"; then
        fail=1
    fi
done

if [ "${fail}" -ne 0 ]; then
    echo "=== Some NELSI v x Taxa runs failed ===" >&2
    exit 1
fi

echo "=== NELSI v (0.0, 0.3, 1.0) x Taxa (${TAXA_LIST}) Sweep completed ==="
