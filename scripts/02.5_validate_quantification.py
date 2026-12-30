import csv
import hashlib
import json
import math
import sys
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
RUN = sys.argv[1]
WORK = DATA / "derived/quantification/task_2.5/pending" / RUN
Q = WORK / "quant"

inventory = DATA / "logs/task_2.4/extended/transcript_inventory.tsv"

with inventory.open() as f:
    reference = {
        row["transcript_id"]: int(row["length"])
        for row in csv.DictReader(f, delimiter="\t")
    }

meta = json.loads((Q / "aux_info/meta_info.json").read_text())
library = json.loads((Q / "lib_format_counts.json").read_text())

expected = int((WORK / "expected_fragments.txt").read_text())

info = json.loads(
    Path("config/02.4_salmon_index_info.json").read_text()
)

print("=== METADATA ===")

for key in (
    "num_processed", "num_mapped", "percent_mapped",
    "num_decoy_fragments", "num_orphan",
    "num_valid_targets", "num_decoy_targets",
    "detected_library_type", "mapping_type",
    "seq_bias_correct", "gc_bias_correct",
    "em_converged", "em_components"
):
    print(key, meta.get(key, "Not reported"))

print("\n=== LIBRARY FORMAT ===")
print(json.dumps(library, indent=2))

assert meta["num_processed"] == expected
assert meta["num_valid_targets"] == len(reference) == 669547
assert meta["num_decoy_targets"] == 194
assert meta["mapping_type"] == "mapping"
assert meta["seq_bias_correct"] is True
assert meta["gc_bias_correct"] is True

for key in (
    "seq_hash", "name_hash",
    "decoy_seq_hash", "decoy_name_hash"
):
    assert meta["index_" + key] == info[key]

short = {
    name for name, length in reference.items()
    if length < 31
}

names = set()
short_zero = 0

tpms = []
counts = []

with (Q / "quant.sf").open() as f:
    reader = csv.DictReader(f, delimiter="\t")

    assert reader.fieldnames == [
        "Name", "Length", "EffectiveLength", "TPM", "NumReads"
    ]

    for row in reader:
        name = row["Name"]

        assert name not in names
        assert name in reference

        names.add(name)

        length = int(row["Length"])
        effective = float(row["EffectiveLength"])
        tpm = float(row["TPM"])
        count = float(row["NumReads"])

        assert length > 0
        assert all(
            math.isfinite(x) and x >= 0
            for x in (effective, tpm, count)
        )

        if count > 0:
            assert effective > 0

        if name in short:
            assert count == 0 and tpm == 0
            short_zero += 1

        tpms.append(tpm)
        counts.append(count)

assert names == set(reference)
assert short_zero == len(short) == 65

total_tpm = math.fsum(tpms)
total_counts = math.fsum(counts)

summary = {
    "run": RUN,
    "status": "PASS",
    "transcripts": len(names),
    "short_transcripts_zero": short_zero,
    "expected_fragments": expected,
    "processed_fragments": meta["num_processed"],
    "mapped_fragments": meta["num_mapped"],
    "mapping_pct": meta["percent_mapped"],
    "decoy_fragments": meta["num_decoy_fragments"],
    "total_tpm": total_tpm,
    "total_estimated_counts": total_counts,
    "count_minus_mapped": total_counts - meta["num_mapped"],
    "detected_library": meta.get("detected_library_type"),
    "quant_sf_sha256": hashlib.file_digest(
        (Q / "quant.sf").open("rb"), "sha256"
    ).hexdigest()
}

(WORK / "quantification_validation.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\n=== VALIDATION SUMMARY ===")
print(json.dumps(summary, indent=2))
