#!/usr/bin/env bash
set -euo pipefail

REF="$HOME/bioinfo_data/references/ensembl116_GRCh38p14"
BASE="https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens"
NAME="Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz"

FILE="$REF/$NAME"
CHECKSUMS="$REF/provenance/gtf_CHECKSUMS"

[[ ! -e "$FILE" && ! -e "$FILE.part" ]]

echo "=== EXTENDED GTF ACQUISITION ==="
date -u

URL="$BASE/$NAME"

EFFECTIVE_URL=$(curl --fail --location --retry 3 \
    --proto '=https' --proto-redir '=https' \
    --connect-timeout 30 \
    --write-out '%{url_effective}' \
    -o "$FILE.part" "$URL")

read -r EXPECTED_SUM EXPECTED_BLOCKS <<< "$(
    awk -v name="$NAME" '$3 == name {print $1, $2}' "$CHECKSUMS"
)"

read -r ACTUAL_SUM ACTUAL_BLOCKS _ < <(sum -r "$FILE.part")

awk -v a="$EXPECTED_SUM" -v b="$ACTUAL_SUM" \
    -v c="$EXPECTED_BLOCKS" -v d="$ACTUAL_BLOCKS" \
    'BEGIN {exit !(a+0 == b+0 && c+0 == d+0)}'

echo "Ensembl checksum: PASS"

gzip -t "$FILE.part"
echo "Gzip integrity: PASS"

SHA=$(sha256sum "$FILE.part" | awk '{print $1}')
BYTES=$(stat -c '%s' "$FILE.part")

mv "$FILE.part" "$FILE"

printf 'gtf_extended\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$NAME" "$URL" "$EFFECTIVE_URL" "$BYTES" \
    "$ACTUAL_SUM" "$ACTUAL_BLOCKS" "$SHA" \
    "$(date -u +%FT%TZ)" >> "$REF/reference_manifest.tsv"

printf '%s  ./%s\n' "$SHA" "$NAME" >> "$REF/SHA256SUMS"

echo "Bytes: $BYTES"
echo "SHA256: $SHA"

echo "=== EXTENDED GTF ACQUISITION PASSED ==="
date -u
