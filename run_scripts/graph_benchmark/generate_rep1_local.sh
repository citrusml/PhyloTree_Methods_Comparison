#!/bin/bash
# Generate rep1 true_tree.nwk, seqs.fasta, true_msa.fasta, and MAFFT msa.fasta locally
# for all 11 graph_benchmark conditions x 7 distances under graph/rep1_samples/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
cd "${REPO_ROOT}"

PY="/Users/aibarakazuki/.micromamba/envs/phylomethod_env/bin/python3"
MAFFT_BIN="/Users/aibarakazuki/.micromamba/envs/phylomethod_env/bin/mafft"
INDELIBLE_BIN="${REPO_ROOT}/bin/indelible"
export NELSI_RSCRIPT="$(which Rscript)"

OUT_BASE="${REPO_ROOT}/graph/rep1_samples"
REP=1
SEED=1

# Format: condition_id:taxa:length:nelsi_v:lba_ratio
CONDITIONS=(
    "default_N32_L500_v06_lba1:32:500:0.6:1.0"
    "lba_N32_L500_v06_lba3:32:500:0.6:3.0"
    "lba_N32_L500_v06_lba5:32:500:0.6:5.0"
    "length_N32_L300_v06_lba1:32:300:0.6:1.0"
    "length_N32_L1000_v06_lba1:32:1000:0.6:1.0"
    "length_N32_L1500_v06_lba1:32:1500:0.6:1.0"
    "nelsi_N32_L500_v00_lba1:32:500:0.0:1.0"
    "nelsi_N32_L500_v03_lba1:32:500:0.3:1.0"
    "nelsi_N32_L500_v10_lba1:32:500:1.0:1.0"
    "taxa_N16_L500_v06_lba1:16:500:0.6:1.0"
    "taxa_N64_L500_v06_lba1:64:500:0.6:1.0"
)
DISTANCES=(0.1 0.2 0.5 1.0 1.5 2.0 3.0)

for entry in "${CONDITIONS[@]}"; do
    IFS=":" read -r cond taxa len v_val lba_val <<< "${entry}"
    echo "=== Generating ${cond} (N=${taxa}, L=${len}, v=${v_val}, LBA=${lba_val}) ==="
    for dist in "${DISTANCES[@]}"; do
        out_dir="${OUT_BASE}/${cond}/D${dist}_L${len}_rep${REP}"
        mkdir -p "${out_dir}"
        if [ -s "${out_dir}/true_tree.nwk" ] && [ -s "${out_dir}/true_msa.fasta" ] && [ -s "${out_dir}/msa.fasta" ]; then
            continue
        fi

        "${PY}" bin/generate_tree.py \
            --taxa "${taxa}" \
            --scale "${dist}" \
            --seed "${SEED}" \
            --model nelsi_kishino \
            --engine nelsi \
            --nelsi_v "${v_val}" \
            --nelsi_initial_rate 1.0 \
            --nelsi_scale_mode root_to_tip \
            --lba_ratio "${lba_val}" \
            --outtree "${out_dir}/true_tree.nwk"

        TREE_STR="$(tr -d '\n\r ' < "${out_dir}/true_tree.nwk")"
        [[ "${TREE_STR}" =~ \;$ ]] || TREE_STR="${TREE_STR};"

        WORK_TMP="$(mktemp -d)"
        cat << EOF > "${WORK_TMP}/control.txt"
[TYPE] AMINOACID 1
[SETTINGS]
  [randomseed] ${SEED}
  [output] FASTA
[MODEL] mymodel
  [submodel] WAG
  [rates] 0 1.0 4
  [insertmodel] POW 1.7 50
  [deletemodel] POW 1.7 50
  [insertrate] 0.10
  [deleterate] 0.10
[TREE] mytree ${TREE_STR}
[PARTITIONS] mypart [mytree mymodel ${len}]
[EVOLVE] mypart 1 sim_${REP}
EOF
        (cd "${WORK_TMP}" && "${INDELIBLE_BIN}" control.txt > /dev/null 2>&1)
        mv "${WORK_TMP}/sim_${REP}.fas" "${out_dir}/seqs.fasta"
        mv "${WORK_TMP}/sim_${REP}_TRUE.fas" "${out_dir}/true_msa.fasta"
        rm -rf "${WORK_TMP}"

        "${MAFFT_BIN}" --threadit 0 --auto "${out_dir}/seqs.fasta" > "${out_dir}/msa.fasta" 2>/dev/null
    done
done

echo "=== Done! Generated $(find "${OUT_BASE}" -name 'msa.fasta' | wc -l | tr -d ' ') rep1 samples under ${OUT_BASE} ==="
