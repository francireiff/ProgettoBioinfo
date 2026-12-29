#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
REF="$DATA/references/ensembl116_GRCh38p14"

WORK=$(mktemp -d "$DATA/tmp/gtf_compare.XXXXXX")
trap 'rm -rf -- "$WORK"' EXIT

export LC_ALL=C

for type in standard extended; do
    if [[ "$type" == "standard" ]]; then
        FILE="$REF/Homo_sapiens.GRCh38.116.gtf.gz"
    else
        FILE="$REF/Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz"
    fi

    echo "Processing $type GTF..."

    gzip -cd "$FILE" |
        grep -v '^#' |
        sort -S 512M -T "$WORK" > "$WORK/$type.txt"
done

echo "=== COMPLETE GTF RECORD COMPARISON ==="

echo "Standard records: $(wc -l < "$WORK/standard.txt")"
echo "Extended records: $(wc -l < "$WORK/extended.txt")"

MISSING=$(comm -23 "$WORK/standard.txt" "$WORK/extended.txt" | wc -l)
ADDED=$(comm -13 "$WORK/standard.txt" "$WORK/extended.txt" | wc -l)

echo "Standard records missing from extended: $MISSING"
echo "Additional extended records: $ADDED"

if [[ "$MISSING" -ne 0 ]]; then
    echo "REVIEW_REQUIRED"
    exit 1
fi

echo "Complete GTF record superset: PASS"
