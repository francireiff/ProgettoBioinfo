#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

ROOT="$HOME/bioinfo_data/derived/trimmed/task_2.3/pending"
LOGS="$HOME/bioinfo_data/logs/task_2.3"

mkdir -p "$LOGS"

exec > >(tee -a "$LOGS/bulk_execution.log") 2>&1

trap 'echo "ERROR: bulk execution suspended at line $LINENO"' ERR

RUNS=(
    SRR32897419
    SRR32897423
    SRR32897422
    SRR32897421
    SRR32897420
    SRR32897417
    SRR32897416
)

for RUN in "${RUNS[@]}"; do

    echo "=== PROCESSING $RUN ==="
    date -u

    bash scripts/02.3_run_trimming.sh "$RUN"

    python3 scripts/02.3_validate_trimmed.py "$RUN"

    WORK="$ROOT/$RUN"

    python3 - "$WORK/validation.json" <<'PY'
import json
import sys

with open(sys.argv[1]) as f:
    d = json.load(f)

if (
    d["status"] != "PASS"
    or d["pair_retention_pct"] < 95
    or d["base_retention_pct"] < 80
):
    sys.exit("REVIEW REQUIRED: validation or retention threshold")

print("Validation and retention thresholds: PASS")
PY

    mkdir "$WORK/post_fastqc"

    micromamba run -n bioinfo-rnaseq fastqc \
        --threads 6 \
        --memory 512 \
        --outdir "$WORK/post_fastqc" \
        "$WORK/${RUN}_1.trimmed.fastq.gz" \
        "$WORK/${RUN}_2.trimmed.fastq.gz"

    python3 - "$ROOT" "$RUN" <<'PY'
import json
import sys
import zipfile
from pathlib import Path

root = Path(sys.argv[1])
run = sys.argv[2]
work = root / run

with open(work / "validation.json") as f:
    current = json.load(f)

for mate in (1, 2):
    path = (
        work / "post_fastqc"
        / f"{run}_{mate}.trimmed_fastqc.zip"
    )

    with zipfile.ZipFile(path) as z:
        name = next(
            n for n in z.namelist()
            if n.endswith("/fastqc_data.txt")
        )
        lines = z.read(name).decode().splitlines()

    counts = [
        int(line.split("\t")[1])
        for line in lines
        if line.startswith("Total Sequences\t")
    ]

    if counts != [current["output_pairs"]]:
        sys.exit("REVIEW REQUIRED: FastQC count mismatch")

    start = next(
        i for i, line in enumerate(lines)
        if line.startswith(">>Adapter Content\t")
    )

    end = lines.index(">>END_MODULE", start)
    names = lines[start + 1].lstrip("#").split("\t")[1:]
    values = [
        line.split("\t")[1:]
        for line in lines[start + 2:end]
    ]

    for i, name in enumerate(names):
        maximum = max(float(row[i]) for row in values)
        print(f"R{mate} {name}: {maximum:.4f}%")

        if maximum > 5:
            sys.exit("REVIEW REQUIRED: residual adapter content")

for path in root.glob("*/validation.json"):
    with open(path) as f:
        other = json.load(f)

    if (
        other["subject"] == current["subject"]
        and other["condition"] != current["condition"]
    ):
        pair_diff = abs(
            current["pair_retention_pct"]
            - other["pair_retention_pct"]
        )
        base_diff = abs(
            current["base_retention_pct"]
            - other["base_retention_pct"]
        )

        print(f"Paired retention difference: {pair_diff:.4f} pp")
        print(f"Base retention difference: {base_diff:.4f} pp")

        if pair_diff > 2 or base_diff > 5:
            sys.exit("REVIEW REQUIRED: pre/post retention difference")

print("Post-trimming checks: PASS")
PY

    echo "=== $RUN COMPLETED ==="
    date -u

done

echo "=== BULK EXECUTION COMPLETED ==="
date -u
