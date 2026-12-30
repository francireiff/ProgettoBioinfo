#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$HOME/bioinfo_data"
RUN="${1:?Usage: 02.5_run_quantification.sh SRR_ID}"

INVENTORY="$REPO/config/02.3_trimmed_fastq_inventory.tsv"
INDEX="$DATA/references/ensembl116_GRCh38p14/salmon_index_k31"

WORK="$DATA/derived/quantification/task_2.5/pending/$RUN"
OUT="$WORK/quant"

echo "=== SALMON VERSION ==="

VERSION=$(micromamba run -n bioinfo-rnaseq salmon --version)
echo "$VERSION"

[[ "$VERSION" == "salmon 2.14.0" ]]

echo "=== INDEX INTEGRITY ==="

(
    cd "$INDEX"
    sha256sum -c "$REPO/config/02.4_salmon_index_SHA256SUMS"
)

echo "=== INPUT VALIDATION ==="

INPUTS=$(python3 - "$INVENTORY" "$DATA" "$RUN" <<'PY'
import csv
import hashlib
import sys
from pathlib import Path

inventory, data, run = sys.argv[1:]
data = Path(data)

with open(inventory) as f:
    rows = [
        r for r in csv.DictReader(f, delimiter="\t")
        if r["sra_run"] == run
    ]

assert len(rows) == 1

row = rows[0]

for mate in ("R1", "R2"):
    path = (data / row[f"{mate}_path"]).resolve()

    assert path.is_relative_to(
        data / "derived/trimmed/task_2.3/validated"
    )

    assert path.stat().st_size == int(row[f"{mate}_bytes"])

    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()

    assert digest == row[f"{mate}_sha256"]

    print(path)

print(row["read_pairs"])
print(row["geo_sample"])
print(row["subject_id"])
print(row["condition"])
PY
)

mapfile -t INPUT <<< "$INPUTS"

[[ ${#INPUT[@]} -eq 6 ]]

R1="${INPUT[0]}"
R2="${INPUT[1]}"
PAIRS="${INPUT[2]}"

echo "Run: $RUN"
echo "Sample: ${INPUT[3]}"
echo "Subject: ${INPUT[4]}"
echo "Condition: ${INPUT[5]}"
echo "Expected fragments: $PAIRS"
echo "R1: $R1"
echo "R2: $R2"
echo "Trimmed FASTQ integrity: PASS"

mkdir -p "$(dirname "$WORK")"
mkdir "$WORK"

printf '%s\n' "$PAIRS" > "$WORK/expected_fragments.txt"

echo "=== QUANTIFICATION START ==="
date -u

free -h > "$WORK/memory_before.txt"
df -h "$DATA" /mnt/c > "$WORK/storage_before.txt"

echo "Output directory: $OUT"
echo "Live log: $WORK/salmon_execution.log"

/usr/bin/time -v -o "$WORK/resource_usage.txt" \
    micromamba run -n bioinfo-rnaseq salmon quant \
        -i "$INDEX" \
        -l A \
        -1 "$R1" \
        -2 "$R2" \
        -p 4 \
        --seqBias \
        --gcBias \
        -o "$OUT" \
    > "$WORK/salmon_execution.log" 2>&1 &

QUANT_PID=$!

echo "Process PID: $QUANT_PID"

set +e

python3 "$REPO/scripts/02.5_monitor_resources.py" \
    "$QUANT_PID" \
    "$WORK/resource_monitor.tsv"

MONITOR_STATUS=$?

wait "$QUANT_PID"
QUANT_STATUS=$?

set -e

echo "=== EXECUTION STATUS ==="
echo "Salmon exit code: $QUANT_STATUS"
echo "Monitor exit code: $MONITOR_STATUS"

free -h > "$WORK/memory_after.txt"
df -h "$DATA" /mnt/c > "$WORK/storage_after.txt"

cat "$WORK/resource_usage.txt"

if [[ "$QUANT_STATUS" -ne 0 || "$MONITOR_STATUS" -ne 0 ]]; then
    echo "REVIEW_REQUIRED"
    exit 1
fi

test -s "$OUT/quant.sf"
test -s "$OUT/aux_info/meta_info.json"

echo "=== QUANTIFICATION COMPLETED: VALIDATION PENDING ==="
date -u
