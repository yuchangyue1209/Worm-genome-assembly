#!/usr/bin/env bash
# Run eggNOG-mapper on the final pre-filter protein set, or check the row count.
# Historical command: ssol_final.emapper.annotations, 2026-08-30,
# eggNOG-mapper 2.1.13. Parameters below preserve that recorded run.
# The current database path alone does not establish its historical version.
set -euo pipefail

PROTEINS=/work/cyu/annotation/ssol-annotation/results/tsa_alignment/ssol_final.proteins.fa
DB=/work/cyu/databases/eggnog_mapper
OUT=/work/cyu/annotation/ssol-annotation/results/functional_final/eggnog
PREFIX=ssol_final
THREADS=${THREADS:-32}
mkdir -p "${OUT}"

for file in "${PROTEINS}" "${DB}/eggnog.db" "${DB}/eggnog.taxa.db" "${DB}/eggnog_proteins.dmnd"; do
    [[ -s "${file}" ]] || { echo "ERROR: missing ${file}" >&2; exit 1; }
done

if [[ "${RUN_EGGNOG:-0}" == 1 ]]; then
    command -v emapper.py >/dev/null || { echo "ERROR: emapper.py not found" >&2; exit 1; }
    emapper.py \
        --data_dir "${DB}" \
        -i "${PROTEINS}" \
        --output "${PREFIX}" \
        --output_dir "${OUT}" \
        --itype proteins \
        -m diamond \
        --cpu "${THREADS}" \
        --sensmode sensitive \
        --evalue 1e-5 \
        --score 60 \
        --pident 20 \
        --query_cover 20 \
        --subject_cover 20 \
        --tax_scope 33208 \
        --target_orthologs all \
        --go_evidence non-electronic \
        --override
fi

ANNOT=${OUT}/${PREFIX}.emapper.annotations
[[ -s "${ANNOT}" ]] || { echo "ERROR: missing ${ANNOT}" >&2; exit 1; }
# This is only a historical row-count check, not a sequence/provenance audit.
rows=$(awk '$0!~/^#/ && NF {n++}END{print n+0}' "${ANNOT}")
[[ "${rows}" -eq 8177 ]] || { echo "ERROR: expected 8177 eggNOG rows, found ${rows}" >&2; exit 1; }
printf 'eggNOG_annotation_rows\t%s\n' "${rows}"
echo "PASS: eggNOG annotation row count matches the historical result (8177)"
echo "NOTE: row count alone does not validate sequences, parameters, database version, or annotation content"
