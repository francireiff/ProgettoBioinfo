#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
REF="$DATA/references/ensembl116_GRCh38p14"
GENTROME="$REF/gentrome"

WORK=$(mktemp -d "$REF/salmon_index_pending.XXXXXX")
INDEX="$WORK/index"

mkdir -p "$WORK/tmp"

echo "=== INDEX BUILD START ==="
echo "Working directory: $WORK"
date -u

(
    cd "$GENTROME"
    sha256sum -c SHA256SUMS
)

VERSION=$(micromamba run -n bioinfo-rnaseq salmon --version)
echo "$VERSION"

[[ "$VERSION" == "salmon 2.14.0" ]]

free -h > "$WORK/memory_before.txt"
df -h "$DATA" /mnt/c > "$WORK/storage_before.txt"
swapon --show > "$WORK/swap_before.txt"

monitor_resources() {
    printf 'UTC\tMemAvailable_KiB\tSwapUsed_KiB\tSalmon_RSS_KiB\tWSL_Free_Bytes\tWindows_Free_Bytes\tSwapIn_Pages\tSwapOut_Pages\n'

    while true; do
        memory=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)

        swap=$(awk '
            /^SwapTotal:/ {total=$2}
            /^SwapFree:/ {free=$2}
            END {print total-free}
        ' /proc/meminfo)

        rss=$(
            { ps -C salmon -o rss= || test "$?" -eq 1; } |
                awk '{sum += $1} END {print sum+0}'
        )

        linux_free=$(df -B1 --output=avail "$DATA" |
            awk 'NR==2 {print $1}')

        windows_free=$(df -B1 --output=avail /mnt/c |
            awk 'NR==2 {print $1}')

        swap_in=$(awk '$1=="pswpin" {print $2}' /proc/vmstat)
        swap_out=$(awk '$1=="pswpout" {print $2}' /proc/vmstat)

        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$(date -u +%FT%TZ)" \
            "$memory" "$swap" "$rss" \
            "$linux_free" "$windows_free" \
            "$swap_in" "$swap_out"

        sleep 30
    done
}

monitor_resources > "$WORK/resource_monitor.tsv" &
MONITOR_PID=$!

trap 'kill "$MONITOR_PID" 2>/dev/null || true' EXIT

echo "=== BUILDING SALMON INDEX ==="
date -u

set +e

/usr/bin/time -v -o "$WORK/resource_usage.txt" \
    micromamba run -n bioinfo-rnaseq salmon index \
        --transcripts "$GENTROME/gentrome.fa" \
        --decoys "$GENTROME/decoys.txt" \
        --index "$INDEX" \
        --kmerLen 31 \
        --threads 4 \
        --ramLimit 2 \
        --keepDuplicates \
        --keepFixedFasta \
        --tmpdir "$WORK/tmp" \
    2>&1 | tee "$WORK/salmon_index.log"

CODES=("${PIPESTATUS[@]}")

set -e

kill "$MONITOR_PID" 2>/dev/null || true
wait "$MONITOR_PID" 2>/dev/null || true

echo "=== EXECUTION STATUS ==="
echo "Salmon exit code: ${CODES[0]}"
echo "Logging exit code: ${CODES[1]}"

free -h > "$WORK/memory_after.txt"
df -h "$DATA" /mnt/c > "$WORK/storage_after.txt"

cat "$WORK/resource_usage.txt"

if [[ "${CODES[0]}" -ne 0 || "${CODES[1]}" -ne 0 ]]; then
    echo "INDEX BUILD FAILED — REVIEW REQUIRED"
    echo "Evidence: $WORK"
    exit 1
fi

echo "=== INDEX OUTPUT ==="
du -sh "$INDEX"
ls -lah "$INDEX"

echo "=== INDEX BUILD COMPLETED — VALIDATION PENDING ==="
date -u
echo "Evidence: $WORK"
