import csv
import json
import struct
import sys
from pathlib import Path

WORK = Path(sys.argv[1])
INDEX = WORK / "index"
REF = WORK.parent
LOG = Path.home() / "bioinfo_data/logs/task_2.4/extended"

with (LOG / "transcript_inventory.tsv").open() as f:
    inventory = {
        row["transcript_id"]: row
        for row in csv.DictReader(f, delimiter="\t")
    }

expected_transcripts = set(inventory)

expected_decoys = set(
    (REF / "gentrome/decoys.txt").read_text().splitlines()
)

info = json.loads((INDEX / "info.json").read_text())

print("=== INDEX CONFIGURATION ===")

assert info["salmon_version"] == "2.14.0"
assert info["k"] == 31
assert info["keep_duplicates"] is True
assert info["num_decoys"] == 194
assert info["num_refs"] == 669741
assert info["has_ec_table"] is True

# Read length-prefixed identifiers from the binary reference table.
with (INDEX / "index.refinfo").open("rb") as f:
    assert f.read(8) == b"PRFINF01"

    count = struct.unpack("<Q", f.read(8))[0]
    names = []

    for _ in range(count):
        size = struct.unpack("<I", f.read(4))[0]

        if not 0 < size < 1024:
            raise ValueError("Invalid reference name length")

        names.append(f.read(size).decode("utf-8"))

    remaining = f.read()

assert count == info["num_refs"]
assert len(names) == len(set(names))

actual = set(names)

assert actual == expected_transcripts | expected_decoys

print("Reference identifier reconciliation: PASS")

first = info["first_decoy_index"]
last = first + info["num_decoys"]

assert set(names[first:last]) == expected_decoys

short = set(names[last:])

assert len(short) == 65
assert short <= expected_transcripts
assert all(int(inventory[name]["length"]) < 31 for name in short)

print("Decoy identification: PASS")
print("Short transcripts:", len(short))

print("\n=== CLEANED REFERENCE VALIDATION ===")

with (WORK / "tmp/cleaned_refs.fa").open() as f:
    cleaned_names = [
        line[1:].split()[0]
        for line in f
        if line.startswith(">")
    ]

assert len(cleaned_names) == len(set(cleaned_names))
assert set(cleaned_names) == actual

print("Cleaned FASTA identifiers: PASS")

print("\n=== DUPLICATE CLUSTER RECONCILIATION ===")

with (INDEX / "duplicate_clusters.tsv").open() as f:
    duplicates = list(csv.DictReader(f, delimiter="\t"))

same_raw_sequence = 0
different_raw_sequence = 0
cross_gene_pairs = 0

for row in duplicates:
    retained = row["RetainedRef"]
    duplicate = row["DuplicateRef"]

    assert retained != duplicate
    assert retained in expected_transcripts
    assert duplicate in expected_transcripts

    a = inventory[retained]
    b = inventory[duplicate]

    if a["sequence_sha256"] == b["sequence_sha256"]:
        same_raw_sequence += 1
    else:
        different_raw_sequence += 1

    if a["gene_id"] != b["gene_id"]:
        cross_gene_pairs += 1

print("Duplicate pairs:", len(duplicates))
print("Identical original sequences:", same_raw_sequence)
print("Different original sequences:", different_raw_sequence)
print("Cross-gene duplicate pairs:", cross_gene_pairs)

summary = {
    "status": "PASS",
    "indexed_references": count,
    "transcripts": len(expected_transcripts),
    "decoys": len(expected_decoys),
    "short_transcripts": len(short),
    "missing_identifiers": 0,
    "unexpected_identifiers": 0,
    "duplicate_pairs": len(duplicates),
    "duplicate_pairs_same_original_sequence": same_raw_sequence,
    "duplicate_pairs_different_original_sequence": different_raw_sequence,
    "cross_gene_duplicate_pairs": cross_gene_pairs,
    "reference_table_remaining_bytes": len(remaining)
}

(WORK / "index_validation.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\n=== INDEX VALIDATION PASSED ===")
print(json.dumps(summary, indent=2))
