#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$HOME/bioinfo_data"
INVENTORY="$REPO/config/02.1_fastq_inventory.tsv"
RUN="${1:?Usage: 02.3_run_trimming.sh SRR_ID}"

echo "cb47d9415b58ad573dcaabca7d1c9362aa04a78e2609cf191127661c2d22e46e  $INVENTORY" \
    | sha256sum -c -

INPUTS=$(python3 - "$INVENTORY" "$DATA" "$RUN" <<'PY'
import csv
import sys
from pathlib import Path

inventory, data, run = sys.argv[1:]
data = Path(data)

with open(inventory) as f:
    rows = [
        r for r in csv.DictReader(f, delimiter="\t")
        if r["sra_run"] == run
    ]

if len(rows) != 1:
    raise ValueError(f"Run not uniquely identified: {run}")

row = rows[0]

for mate in ("R1", "R2"):
    path = data / row[f"{mate}_path"]

    if path.stat().st_size != int(row[f"{mate}_bytes"]):
        raise ValueError(f"Unexpected input size: {path}")

    print(path)
PY
)

mapfile -t FASTQS <<< "$INPUTS"

[[ ${#FASTQS[@]} -eq 2 ]]

WORK="$DATA/derived/trimmed/task_2.3/pending/$RUN"

mkdir -p "$(dirname "$WORK")"
mkdir "$WORK"

exec > >(tee "$WORK/trimming_execution.log") 2>&1

echo "=== TRIMMING START ==="
date -u
echo "Run: $RUN"

VERSION=$(micromamba run -n bioinfo-trimming cutadapt --version)
echo "Cutadapt: $VERSION"
[[ "$VERSION" == "5.2" ]]

micromamba run -n bioinfo-trimming cutadapt \
    -j 6 \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -O 5 \
    -e 0.1 \
    --no-indels \
    --minimum-length 35 \
    --pair-filter=any \
    --compression-level=1 \
    --json "$WORK/$RUN.cutadapt.json" \
    -o "$WORK/${RUN}_1.trimmed.fastq.gz" \
    -p "$WORK/${RUN}_2.trimmed.fastq.gz" \
    "${FASTQS[0]}" "${FASTQS[1]}"

echo "=== OUTPUT FILES ==="
ls -lh "$WORK"

echo "=== TRIMMING COMPLETED: VALIDATION PENDING ==="
date -u
