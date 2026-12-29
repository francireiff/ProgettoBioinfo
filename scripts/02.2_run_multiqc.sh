#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
INPUT="$DATA/derived/qc/task_2.2/fastqc"
OUT="$DATA/derived/qc/task_2.2/multiqc"
LOG="$DATA/logs/task_2.2"

mkdir -p "$OUT" "$LOG"

if [[ -n "$(find "$OUT" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: MultiQC output directory is not empty"
    exit 1
fi

exec > >(tee "$LOG/multiqc_execution.log") 2>&1

echo "=== MULTIQC EXECUTION ==="
date -u

micromamba run -n bioinfo-rnaseq multiqc --version

echo "=== INPUT VALIDATION ==="

ZIP_COUNT=$(find "$INPUT" -maxdepth 1 \
    -name '*_fastqc.zip' | wc -l)

[[ "$ZIP_COUNT" -eq 16 ]]

echo "FastQC archives: $ZIP_COUNT"

echo "=== RUNNING MULTIQC ==="

micromamba run -n bioinfo-rnaseq multiqc \
    "$INPUT" \
    --module fastqc \
    --outdir "$OUT" \
    --filename multiqc_report.html

echo "=== OUTPUT VALIDATION ==="

test -s "$OUT/multiqc_report.html"
test -d "$OUT/multiqc_report_data"

find "$OUT" -maxdepth 2 -type f | sort

echo "=== MULTIQC EXECUTION PASSED ==="
date -u
