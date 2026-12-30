#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

ROOT="$HOME/bioinfo_data/derived/quantification/task_2.5/pending"
LOGS="$HOME/bioinfo_data/logs/task_2.5"

mkdir -p "$LOGS"

exec > >(tee -a "$LOGS/bulk_execution.log") 2>&1

trap 'echo "ERROR: bulk execution suspended at line $LINENO"' ERR

RUNS=(
    SRR32897421
    SRR32897423
    SRR32897422
    SRR32897419
    SRR32897418
    SRR32897417
    SRR32897416
)

echo "=== BULK QUANTIFICATION START ==="
date -u

for RUN in "${RUNS[@]}"; do

    echo "=== PROCESSING $RUN ==="
    date -u

    bash scripts/02.5_run_quantification.sh "$RUN"

    python3 scripts/02.5_validate_quantification.py "$RUN"

    python3 - "$ROOT/$RUN/quantification_validation.json" <<'PY'
import json
import sys

with open(sys.argv[1]) as f:
    d = json.load(f)

if d["status"] != "PASS":
    sys.exit("REVIEW REQUIRED: validation failed")

if d["detected_library"] != "ISR":
    sys.exit("REVIEW REQUIRED: unexpected library orientation")

if d["processed_fragments"] != d["expected_fragments"]:
    sys.exit("REVIEW REQUIRED: fragment count mismatch")

if d["transcripts"] != 669547:
    sys.exit("REVIEW REQUIRED: transcript count mismatch")

if d["short_transcripts_zero"] != 65:
    sys.exit("REVIEW REQUIRED: sub-k transcript discrepancy")

if d["mapped_fragments"] <= 0:
    sys.exit("REVIEW REQUIRED: no mapped fragments")

print("Validation and consistency checks: PASS")
print(f"Mapping rate: {d['mapping_pct']:.2f}%")
print(f"Library type: {d['detected_library']}")
PY

    echo "=== $RUN COMPLETED ==="
    date -u

done

echo "=== BULK QUANTIFICATION COMPLETED ==="
date -u
