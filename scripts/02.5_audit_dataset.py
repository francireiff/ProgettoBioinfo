import csv
import hashlib
import json
import math
import re
from collections import defaultdict
from datetime import datetime
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
ROOT = DATA / "derived/quantification/task_2.5/pending"
OUT = DATA / "logs/task_2.5"

with open("config/02.3_trimmed_fastq_inventory.tsv") as f:
    inventory = list(csv.DictReader(f, delimiter="\t"))

with (
    DATA / "logs/task_2.4/extended/transcript_inventory.tsv"
).open() as f:
    reference = {
        r["transcript_id"]: int(r["length"])
        for r in csv.DictReader(f, delimiter="\t")
    }

index = json.loads(
    Path("config/02.4_salmon_index_info.json").read_text()
)

short = {name for name, length in reference.items() if length < 31}

assert len(inventory) == 8
assert len(reference) == 669547
assert len(short) == 65

runs = {r["sra_run"] for r in inventory}
assert len(runs) == 8

assert {p.name for p in ROOT.iterdir() if p.is_dir()} == runs

pairs = defaultdict(set)

for row in inventory:
    pairs[row["subject_id"]].add(row["condition"])

assert len(pairs) == 4
assert all(v == {"pre", "post"} for v in pairs.values())

results = []
reference_order = None


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


for row in inventory:
    run = row["sra_run"]
    work = ROOT / run
    quant = work / "quant"
    path = quant / "quant.sf"

    meta = json.loads(
        (quant / "aux_info/meta_info.json").read_text()
    )

    lib = json.loads(
        (quant / "lib_format_counts.json").read_text()
    )

    previous = json.loads(
        (work / "quantification_validation.json").read_text()
    )

    expected = int(row["read_pairs"])
    processed = meta["num_processed"]
    mapped = meta["num_mapped"]
    decoy = meta["num_decoy_fragments"]
    incompatible = lib["num_incompatible_fragments"]

    initial_mapped = mapped + incompatible
    residual = processed - initial_mapped - decoy

    assert processed == expected
    assert residual >= 0
    assert lib["num_compatible_fragments"] == mapped
    assert lib["num_assigned_fragments"] == mapped

    assert 0 < mapped <= processed
    assert 0 <= meta["num_orphan"] <= mapped

    assert math.isclose(
        meta["percent_mapped"],
        100 * mapped / processed,
        abs_tol=0.000001
    )

    assert math.isclose(
        lib["compatible_fragment_ratio"],
        mapped / initial_mapped,
        abs_tol=0.000001
    )

    assert meta["detected_library_type"] == "ISR"
    assert lib["expected_format"] == "ISR"

    assert meta["seq_bias_correct"] is True
    assert meta["gc_bias_correct"] is True
    assert meta["mapping_type"] == "mapping"
    assert meta["em_converged"] is True

    assert meta["num_valid_targets"] == 669547
    assert meta["num_decoy_targets"] == 194

    for key in (
        "seq_hash", "name_hash",
        "decoy_seq_hash", "decoy_name_hash"
    ):
        assert meta["index_" + key] == index[key]

    expected_reads = [
        str((DATA / row[f"{mate}_path"]).resolve())
        for mate in ("R1", "R2")
    ]

    assert lib["read_files"] == expected_reads

    digest = sha256(path)
    assert digest == previous["quant_sf_sha256"]

    names = []
    observed = set()
    counts = []
    tpms = []
    short_zero = 0

    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")

        assert reader.fieldnames == [
            "Name", "Length", "EffectiveLength",
            "TPM", "NumReads"
        ]

        for r in reader:
            name = r["Name"]
            length = int(r["Length"])
            effective = float(r["EffectiveLength"])
            count = float(r["NumReads"])
            tpm = float(r["TPM"])

            assert name not in observed
            assert name in reference
            assert length > 0

            assert all(
                math.isfinite(x) and x >= 0
                for x in (effective, count, tpm)
            )

            if count > 0:
                assert effective > 0

            if name in short:
                assert count == 0 and tpm == 0
                short_zero += 1

            observed.add(name)
            names.append((name, length))
            counts.append(count)
            tpms.append(tpm)

    assert observed == set(reference)
    assert short_zero == 65

    # Compare names, order and reference lengths across libraries.
    if reference_order is None:
        reference_order = names
    else:
        assert names == reference_order

    total_counts = math.fsum(counts)
    total_tpm = math.fsum(tpms)

    # Export precision: 3 decimals for counts, 6 for TPM.
    count_tolerance = len(names) * 0.0005 + 0.001
    tpm_tolerance = len(names) * 0.0000005 + 0.000001

    assert abs(total_counts - mapped) <= count_tolerance
    assert abs(total_tpm - 1_000_000) <= tpm_tolerance

    with (work / "resource_monitor.tsv").open() as f:
        resources = list(csv.DictReader(f, delimiter="\t"))

    assert resources
    assert any(int(r["Salmon_RSS_KiB"]) > 0 for r in resources)

    usage = (work / "resource_usage.txt").read_text()

    def extract(pattern):
        match = re.search(pattern, usage)
        assert match is not None, pattern
        return match.group(1)

    duration = extract(
        r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)"
    )

    peak_rss = int(extract(
        r"Maximum resident set size \(kbytes\): (\d+)"
    ))

    assert extract(r"Exit status: (\d+)") == "0"

    duration_seconds = 0

    for value in duration.split(":"):
        duration_seconds = duration_seconds * 60 + float(value)

    timestamps = [
        datetime.fromisoformat(r["UTC"]) for r in resources
    ]

    gaps = [
        (b - a).total_seconds()
        for a, b in zip(timestamps, timestamps[1:])
    ]

    em = meta["em_components"]

    results.append({
        "geo_sample": row["geo_sample"],
        "subject_id": row["subject_id"],
        "condition": row["condition"],
        "sra_run": run,
        "expected_fragments": expected,
        "processed_fragments": processed,
        "initial_mapped_fragments": initial_mapped,
        "quantified_fragments": mapped,
        "mapping_pct": 100 * mapped / processed,
        "decoy_fragments": decoy,
        "decoy_pct": 100 * decoy / processed,
        "incompatible_fragments": incompatible,
        "residual_fragments": residual,
        "orphan_fragments": meta["num_orphan"],
        "library_type": lib["expected_format"],
        "compatibility_pct": 100 * lib["compatible_fragment_ratio"],
        "transcripts": len(names),
        "short_transcripts_zero": short_zero,
        "total_tpm": total_tpm,
        "total_estimated_counts": total_counts,
        "count_minus_mapped": total_counts - mapped,
        "em_unconverged_components": em["num_unconverged"],
        "em_components_at_cap": em["num_at_max_iter"],
        "em_fragment_pct_at_cap": 100 * em["fraction_reads_at_max_iter"],
        "duration_seconds": duration_seconds,
        "peak_rss_gib": peak_rss / 1024**2,
        "peak_sampled_swap_gib": max(
            int(r["SwapUsed_KiB"]) for r in resources
        ) / 1024**2,
        "min_available_ram_gib": min(
            int(r["MemAvailable_KiB"]) for r in resources
        ) / 1024**2,
        "resource_measurements": len(resources),
        "max_monitor_gap_seconds": max(gaps, default=0),
        "quant_sf_bytes": path.stat().st_size,
        "quant_sf_sha256": digest,
        "quant_sf_path": str(path.relative_to(DATA)),
        "status": "PASS"
    })

    print(
        f"PASS {run} {row['subject_id']} {row['condition']} "
        f"mapping={100*mapped/processed:.2f}% "
        f"decoy={100*decoy/processed:.2f}% "
        f"compatibility={100*lib['compatible_fragment_ratio']:.2f}%"
    )

output = OUT / "02.5_quantification_audit.tsv"

with output.open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(results[0]),
        delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)

print("\n=== DATASET AUDIT PASSED ===")
print("Samples:", len(results))
print("Biological pairs:", len(pairs))
print("Processed fragments:",
      sum(r["processed_fragments"] for r in results))
print("Quantified fragments:",
      sum(r["quantified_fragments"] for r in results))
print("Decoy fragments:",
      sum(r["decoy_fragments"] for r in results))
print("Incompatible fragments:",
      sum(r["incompatible_fragments"] for r in results))
print("Residual fragments:",
      sum(r["residual_fragments"] for r in results))
print("Audit:", output)
