#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$HOME/bioinfo_data"
INVENTORY="$REPO/config/02.1_fastq_inventory.tsv"
OUT="$DATA/derived/qc/task_2.2/fastqc"
LOG="$DATA/logs/task_2.2"

mkdir -p "$OUT" "$LOG"

exec > >(tee "$LOG/fastqc_execution.log") 2>&1

echo "=== FASTQC EXECUTION ==="
date -u

echo "=== INVENTORY CHECKSUM ==="
echo "cb47d9415b58ad573dcaabca7d1c9362aa04a78e2609cf191127661c2d22e46e  $INVENTORY" \
    | sha256sum -c -

echo "=== SOFTWARE VERSION ==="
micromamba run -n bioinfo-rnaseq fastqc --version

echo "=== INPUT SELECTION ==="

python3 - "$INVENTORY" "$DATA" > "$LOG/fastqc_inputs.txt" <<'PY'
import csv
import sys
from pathlib import Path

inventory = Path(sys.argv[1])
data = Path(sys.argv[2])

with inventory.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

if len(rows) != 8:
    raise RuntimeError("Expected exactly 8 samples")

paths = []

for row in rows:
    for mate in ("R1", "R2"):
        path = data / row[f"{mate}_path"]

        if not path.is_file():
            raise FileNotFoundError(path)

        if path.stat().st_size != int(row[f"{mate}_bytes"]):
            raise RuntimeError(f"Unexpected file size: {path}")

        paths.append(str(path))

if len(paths) != 16 or len(set(paths)) != 16:
    raise RuntimeError("Expected 16 unique FASTQ files")

print("\n".join(paths))
PY

mapfile -t FASTQS < "$LOG/fastqc_inputs.txt"

printf '%s\n' "${FASTQS[@]}"

if [[ -n "$(find "$OUT" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: FastQC output directory is not empty"
    exit 1
fi

echo "=== RUNNING FASTQC ==="
date -u

micromamba run -n bioinfo-rnaseq fastqc \
    --threads 6 \
    --memory 512 \
    --outdir "$OUT" \
    "${FASTQS[@]}"

echo "=== OUTPUT VALIDATION ==="

for fq in "${FASTQS[@]}"; do
    name="$(basename "$fq" .fastq.gz)"

    test -s "$OUT/${name}_fastqc.html"
    test -s "$OUT/${name}_fastqc.zip"

    echo "PASS: $name"
done

HTML_COUNT=$(find "$OUT" -maxdepth 1 -name '*_fastqc.html' | wc -l)
ZIP_COUNT=$(find "$OUT" -maxdepth 1 -name '*_fastqc.zip' | wc -l)

[[ "$HTML_COUNT" -eq 16 ]]
[[ "$ZIP_COUNT" -eq 16 ]]

echo "HTML reports: $HTML_COUNT"
echo "ZIP archives: $ZIP_COUNT"

echo "=== FASTQC EXECUTION PASSED ==="
date -u
