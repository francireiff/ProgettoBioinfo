#!/usr/bin/env bash
set -euo pipefail

REF="$HOME/bioinfo_data/references/ensembl116_GRCh38p14"
OUT="$REF/gentrome"

echo "=== REFERENCE INTEGRITY ==="

(
    cd "$REF"
    sha256sum -c SHA256SUMS
)

mkdir "$OUT"

echo "=== GENTROME CONSTRUCTION ==="
date -u

gzip -cd \
    "$REF/Homo_sapiens.GRCh38.cdna.all.fa.gz" \
    "$REF/Homo_sapiens.GRCh38.ncrna.fa.gz" \
    "$REF/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" \
    > "$OUT/gentrome.fa.part"

echo "=== DECOY EXTRACTION ==="

gzip -cd "$REF/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" |
    awk '/^>/ {print substr($1, 2)}' > "$OUT/decoys.txt"

echo "=== HEADER VALIDATION ==="

python3 - "$OUT" <<'PY'
import csv
import sys
from pathlib import Path

out = Path(sys.argv[1])

inventory = (
    Path.home() / "bioinfo_data/logs/task_2.4/extended"
    / "transcript_inventory.tsv"
)

with inventory.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

expected = {r["transcript_id"] for r in rows}

decoys = (out / "decoys.txt").read_text().splitlines()

with (out / "gentrome.fa.part").open() as f:
    headers = [
        line[1:].split()[0]
        for line in f
        if line.startswith(">")
    ]

assert len(headers) == len(set(headers)), "Duplicate identifiers"
assert len(expected) == 669547
assert len(decoys) == len(set(decoys)) == 194
assert set(headers[:-len(decoys)]) == expected
assert headers[-len(decoys):] == decoys
assert not expected.intersection(decoys)

print("Transcript sequences:", len(expected))
print("Transcript bases:", sum(int(r["length"]) for r in rows))
print("Transcripts shorter than k=31:",
      sum(int(r["length"]) < 31 for r in rows))
print("Decoy sequences:", len(decoys))
print("Total sequences:", len(headers))
print("Header validation: PASS")
PY

mv "$OUT/gentrome.fa.part" "$OUT/gentrome.fa"

(
    cd "$OUT"
    sha256sum gentrome.fa decoys.txt > SHA256SUMS
    sha256sum -c SHA256SUMS
)

ls -lh "$OUT"

echo "=== GENTROME PREPARATION PASSED ==="
date -u
