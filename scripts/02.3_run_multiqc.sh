#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
ROOT="$DATA/derived/trimmed/task_2.3/pending"
OUT="$DATA/derived/qc/task_2.3/multiqc"
LOGS="$DATA/logs/task_2.3"

mkdir -p "$OUT" "$LOGS"

mapfile -t REPORTS < <(
    find "$ROOT" -type f \
        -path '*/post_fastqc/*_fastqc.zip' | sort
)

[[ ${#REPORTS[@]} -eq 16 ]]

micromamba run -n bioinfo-rnaseq multiqc \
    --module fastqc \
    --outdir "$OUT" \
    --filename multiqc_report.html \
    "${REPORTS[@]}" \
    2>&1 | tee "$LOGS/multiqc_execution.log"
