#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
TOOLS="$DATA/tmp/task_2.1"
MANIFEST="$TOOLS/approved_run_manifest.tsv"
LOGDIR="$DATA/logs/task_2.1"

EXPECTED_SHA="a7f3a09adbee2aa233b4eb1aaf3d08f8682ea926bd8797d387445539ed3ba23a"

ACTUAL_SHA=$(sha256sum "$MANIFEST" | cut -d' ' -f1)
[[ "$ACTUAL_SHA" == "$EXPECTED_SHA" ]] || {
    echo "ERROR: approved manifest checksum mismatch"
    exit 1
}

mkdir -p "$DATA/raw/sra" "$DATA/raw/fastq" "$LOGDIR"

RUN_LIST=$(python3 - "$MANIFEST" <<'PY'
import csv
import sys

with open(sys.argv[1], encoding="utf-8-sig") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

runs = [r["sra_run"] for r in rows]

assert len(runs) == len(set(runs)) == 8
assert all(r["layout"] == "PAIRED" for r in rows)

print("\n".join(runs))
PY
)

mapfile -t RUNS <<< "$RUN_LIST"

for RUN in "${RUNS[@]}"; do

    FINAL="$DATA/raw/fastq/$RUN"
    VALIDATION="$LOGDIR/$RUN.validation.json"

    if [[ -e "$FINAL" || -e "$VALIDATION" ]]; then

        python3 - "$VALIDATION" "$FINAL" "$RUN" "$EXPECTED_SHA" <<'PY'
import json
import sys
from pathlib import Path

result = json.loads(Path(sys.argv[1]).read_text())
folder = Path(sys.argv[2])

assert result["status"] == "PASS"
assert result["run"] == sys.argv[3]
assert result["manifest_sha256"] == sys.argv[4]

for mate in ("R1", "R2"):
    entry = result[mate]
    path = folder / entry["filename"]
    assert path.is_file()
    assert path.stat().st_size == entry["bytes"]

print(f"Skipping previously validated run: {result['run']}")
PY
        continue
    fi

    HOST_FREE=$(df -B1 --output=avail /mnt/c | tail -n 1)
    WSL_FREE=$(df -B1 --output=avail "$DATA" | tail -n 1)
    MIN_FREE=$((100 * 1024**3))

    if (( HOST_FREE < MIN_FREE || WSL_FREE < MIN_FREE )); then
        echo "ERROR: insufficient free disk space"
        exit 1
    fi

    WORK=$(mktemp -d "$DATA/tmp/2.1_${RUN}.XXXXXX")
    LOG="$LOGDIR/$(basename "$WORK").log"

    mkdir -p "$WORK/fastq" "$WORK/scratch"

    (
        set -euo pipefail

        exec > >(tee "$LOG") 2>&1

        echo "=== START: $RUN ==="
        date -u

        echo "=== DOWNLOAD ==="
        date -u

        micromamba run -n bioinfo-rnaseq \
            prefetch "$RUN" -O "$DATA/raw/sra"

        SRA="$DATA/raw/sra/$RUN/$RUN.sra"

        test -s "$SRA"

        echo "=== SRA VALIDATION ==="
        date -u

        micromamba run -n bioinfo-rnaseq \
            vdb-validate "$SRA"

        echo "=== FASTQ EXTRACTION ==="
        date -u

        micromamba run -n bioinfo-rnaseq \
            fasterq-dump "$SRA" \
            --split-3 \
            --skip-technical \
            --threads 6 \
            --temp "$WORK/scratch" \
            -O "$WORK/fastq" \
            --size-check on

        R1="$WORK/fastq/${RUN}_1.fastq"
        R2="$WORK/fastq/${RUN}_2.fastq"
        SINGLE="$WORK/fastq/${RUN}.fastq"

        if [[ -s "$SINGLE" ]]; then
            echo "ERROR: unpaired reads detected"
            exit 1
        fi

        if [[ -f "$SINGLE" ]]; then
            rm -- "$SINGLE"
        fi

        test -s "$R1"
        test -s "$R2"

        echo "=== PARALLEL COMPRESSION ==="
        date -u

        gzip -1 -n "$R1" &
        PID1=$!

        gzip -1 -n "$R2" &
        PID2=$!

        STATUS=0

        wait "$PID1" || STATUS=1
        wait "$PID2" || STATUS=1

        if [[ "$STATUS" -ne 0 ]]; then
            echo "ERROR: compression failed"
            exit 1
        fi

        echo "=== FASTQ VALIDATION ==="
        date -u

        python3 "$TOOLS/validate_fastq.py" \
            "$MANIFEST" "$RUN" "$WORK/fastq" "$SRA" \
            | tee "$VALIDATION.partial"

        echo "=== FINALIZE ==="

        test ! -e "$FINAL"

        mv -T "$WORK/fastq" "$FINAL"
        mv "$VALIDATION.partial" "$VALIDATION"

        ls -lh "$FINAL"

        echo "=== AVAILABLE SPACE ==="
        df -h "$DATA" /mnt/c

        echo "=== COMPLETED: $RUN ==="
        date -u
    )

done

echo "=== ALL RUNS COMPLETED ==="
date -u
