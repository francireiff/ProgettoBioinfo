#!/usr/bin/env bash
set -euo pipefail

DATA="$HOME/bioinfo_data"
BASE="https://ftp.ensembl.org/pub/release-116"
REF="$DATA/references/ensembl116_GRCh38p14"
LOG="$DATA/logs/task_2.4"

mkdir -p "$LOG" "$DATA/references"

if [[ -e "$REF" ]]; then
    echo "ERROR: Reference directory already exists."
    exit 1
fi

WORK=$(mktemp -d "$DATA/references/.ensembl116_pending.XXXXXX")
mkdir -p "$WORK/provenance"

echo "Working directory: $WORK"
date -u

MANIFEST="$WORK/reference_manifest.tsv"

printf 'Resource\tFilename\tURL\tEffective_URL\tBytes\tBSD_checksum\tBSD_blocks\tSHA256\tRetrieved_UTC\n' \
    > "$MANIFEST"

download_reference() {
    local resource="$1"
    local directory="$2"
    local filename="$3"
    local expected_bytes="$4"

    local url="$BASE/$directory/$filename"
    local checksums="$WORK/provenance/${resource}_CHECKSUMS"
    local file="$WORK/$filename"

    echo
    echo "=== $resource ==="

    curl --fail --location --retry 3 \
        --proto '=https' --proto-redir '=https' \
        --connect-timeout 30 \
        "$BASE/$directory/CHECKSUMS" \
        -o "$checksums"

    effective_url=$(curl --fail --location --retry 3 \
        --proto '=https' --proto-redir '=https' \
        --connect-timeout 30 \
        --write-out '%{url_effective}' \
        -o "$file.part" "$url")

    bytes=$(stat -c '%s' "$file.part")

    if [[ "$bytes" -ne "$expected_bytes" ]]; then
        echo "ERROR: Unexpected file size: $bytes"
        exit 1
    fi

    mapfile -t matches < <(
        awk -v name="$filename" \
            '$3 == name {print $1, $2}' "$checksums"
    )

    [[ ${#matches[@]} -eq 1 ]]

    read -r expected_sum expected_blocks <<< "${matches[0]}"
    read -r actual_sum actual_blocks _ < <(sum -r "$file.part")

    if ! awk -v a="$expected_sum" -v b="$actual_sum" \
             -v c="$expected_blocks" -v d="$actual_blocks" \
             'BEGIN {exit !(a+0 == b+0 && c+0 == d+0)}'
    then
        echo "ERROR: Ensembl checksum mismatch."
        exit 1
    fi

    echo "Ensembl checksum: PASS"

    gzip -t "$file.part"
    echo "Gzip integrity: PASS"

    sha=$(sha256sum "$file.part" | awk '{print $1}')

    mv "$file.part" "$file"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$resource" "$filename" "$url" "$effective_url" \
        "$bytes" "$actual_sum" "$actual_blocks" "$sha" \
        "$(date -u +%FT%TZ)" >> "$MANIFEST"

    echo "Bytes: $bytes"
    echo "SHA256: $sha"
    echo "Validation: PASS"
}

download_reference \
    cdna fasta/homo_sapiens/cdna \
    Homo_sapiens.GRCh38.cdna.all.fa.gz 183898799

download_reference \
    ncrna fasta/homo_sapiens/ncrna \
    Homo_sapiens.GRCh38.ncrna.fa.gz 41013640

download_reference \
    gtf gtf/homo_sapiens \
    Homo_sapiens.GRCh38.116.gtf.gz 141121632

download_reference \
    genome fasta/homo_sapiens/dna \
    Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz 881964081

(
    cd "$WORK"
    sha256sum ./*.gz > SHA256SUMS
    sha256sum -c SHA256SUMS
)

mv -T "$WORK" "$REF"

echo
echo "=== REFERENCE ACQUISITION PASSED ==="
ls -lh "$REF"
cat "$REF/reference_manifest.tsv"
date -u
