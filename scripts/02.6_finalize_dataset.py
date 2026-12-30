import csv
import hashlib
import json
import shutil
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
ROOT = DATA / "derived/gene_level/task_2.6"

MAPPING = ROOT / "tx2gene"
PENDING = ROOT / "pending_aggregation"
FINAL = ROOT / "validated"

assert MAPPING.is_dir()
assert PENDING.is_dir()
assert not FINAL.exists()

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

print("=== VALIDATION EVIDENCE ===")

mapping_summary = json.loads(
    (MAPPING / "summary.json").read_text()
)

assert mapping_summary["status"] == "PASS"
assert mapping_summary["mapped_transcripts"] == 669547
assert mapping_summary["stable_genes"] == 85308

with (PENDING / "aggregation_summary.tsv").open() as f:
    summary = {
        row["metric"]: row["value"]
        for row in csv.DictReader(f, delimiter="\t")
    }

assert summary["status"] == "PASS"
assert int(summary["genes"]) == 85308
assert int(summary["samples"]) == 8
assert int(summary["invalid_effective_lengths"]) == 0

with (PENDING / "aggregation_audit.tsv").open() as f:
    audit = list(csv.DictReader(f, delimiter="\t"))

assert len(audit) == 8
assert all(row["status"] == "PASS" for row in audit)

print("Validation evidence: PASS")

print("=== MAPPING CHECKSUMS ===")

for line in (MAPPING / "SHA256SUMS").read_text().splitlines():
    expected, filename = line.split(maxsplit=1)
    assert sha256(MAPPING / filename) == expected
    print("PASS", filename)

required = {
    "tximport.rds",
    "dds_unfitted.rds",
    "gene_estimated_counts.tsv",
    "gene_rounded_counts.tsv",
    "gene_tpm.tsv",
    "gene_effective_lengths.tsv",
    "sample_metadata.tsv",
    "sessionInfo.txt",
    "tximport_length_handling.txt",
    "aggregation_audit.tsv",
    "aggregation_summary.tsv"
}

assert {
    path.name for path in PENDING.iterdir()
    if path.is_file()
} == required

print("=== OUTPUT CHECKSUMS ===")

hashes = {
    name: sha256(PENDING / name)
    for name in sorted(required)
}

PENDING.rename(FINAL)

for name, expected in hashes.items():
    assert sha256(FINAL / name) == expected
    print("PASS", name)

print("=== FINAL MANIFEST ===")

manifest = ROOT / "gene_dataset_manifest.tsv"

with manifest.open("w", newline="") as f:

    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "artifact", "relative_path", "bytes", "sha256"
    ])

    for directory in (MAPPING, FINAL):
        for path in sorted(directory.iterdir()):

            if path.is_file():

                writer.writerow([
                    path.name,
                    path.relative_to(DATA),
                    path.stat().st_size,
                    sha256(path)
                ])

print("=== EXPORTING REPOSITORY EVIDENCE ===")

Path("config").mkdir(exist_ok=True)
Path("results").mkdir(exist_ok=True)

exports = {
    manifest:
        "config/02.6_gene_dataset_manifest.tsv",

    FINAL / "sample_metadata.tsv":
        "config/02.6_sample_metadata.tsv",

    MAPPING / "summary.json":
        "results/02.6_mapping_summary.json",

    MAPPING / "mapping_audit.tsv":
        "results/02.6_mapping_audit.tsv",

    FINAL / "aggregation_summary.tsv":
        "results/02.6_aggregation_summary.tsv",

    FINAL / "aggregation_audit.tsv":
        "results/02.6_aggregation_audit.tsv",

    FINAL / "sessionInfo.txt":
        "results/02.6_sessionInfo.txt",

    FINAL / "tximport_length_handling.txt":
        "results/02.6_tximport_length_handling.txt"
}

for source, destination in exports.items():
    shutil.copyfile(source, destination)
    assert sha256(source) == sha256(Path(destination))
    print("PASS", destination)

print("Manifest SHA256:", sha256(manifest))
print("Final dataset:", FINAL)
print("=== FINALIZATION PASSED ===")
