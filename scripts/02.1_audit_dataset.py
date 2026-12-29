import csv
import hashlib
import json
from pathlib import Path

data = Path.home() / "bioinfo_data"
tools = data / "tmp/task_2.1"
logs = data / "logs/task_2.1"

def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def load_tsv(path):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

manifest = tools / "approved_run_manifest.tsv"
manifest_hash = sha256(manifest)

assert manifest_hash == (
    "a7f3a09adbee2aa233b4eb1aaf3d08f8682"
    "ea926bd8797d387445539ed3ba23a"
)

runs = load_tsv(manifest)
samples = load_tsv(tools / "approved_sample_manifest.tsv")
sample_map = {r["geo_sample"]: r for r in samples}

expected_runs = {r["sra_run"] for r in runs}

assert len(runs) == len(expected_runs) == 8
assert len(samples) == len(sample_map) == 8

assert set(p.name for p in (data / "raw/fastq").iterdir()) \
    == expected_runs

assert {p.name for p in logs.glob("*.validation.json")} \
    == {f"{run}.validation.json" for run in expected_runs}

assert not list(logs.glob("*.validation.json.partial"))

expected_design = {
    (subject, condition)
    for subject in ("08", "09", "10", "11")
    for condition in ("pre", "post")
}

assert {
    (r["subject_id"], r["condition"]) for r in runs
} == expected_design

inventory = []

for row in runs:
    run = row["sra_run"]
    sample = sample_map[row["geo_sample"]]

    assert sample["sra_runs"] == run
    assert sample["subject_id"] == row["subject_id"]
    assert sample["condition"] == row["condition"]

    result = json.loads(
        (logs / f"{run}.validation.json").read_text()
    )

    assert result["status"] == "PASS"
    assert result["run"] == run
    assert result["sample"] == row["geo_sample"]
    assert result["subject"] == row["subject_id"]
    assert result["condition"] == row["condition"]
    assert result["manifest_sha256"] == manifest_hash
    assert result["pairs"] == int(row["spots_with_mates"])
    assert result["total_reads"] == 2 * result["pairs"]
    assert result["total_bases"] == int(row["bases"])

    folder = data / "raw/fastq" / run

    assert {p.name for p in folder.iterdir()} == {
        f"{run}_1.fastq.gz",
        f"{run}_2.fastq.gz"
    }

    entry = {
        "geo_sample": row["geo_sample"],
        "subject_id": row["subject_id"],
        "condition": row["condition"],
        "sra_run": run,
        "read_pairs": result["pairs"],
        "total_reads": result["total_reads"],
        "total_bases": result["total_bases"]
    }

    archive = data / "raw/sra" / run / f"{run}.sra"

    assert archive.stat().st_size == result["archive"]["bytes"]
    assert sha256(archive) == result["archive"]["sha256"]

    entry["archive_bytes"] = archive.stat().st_size
    entry["archive_sha256"] = result["archive"]["sha256"]

    for mate, number in (("R1", 1), ("R2", 2)):
        path = folder / f"{run}_{number}.fastq.gz"
        info = result[mate]

        assert path.stat().st_size == info["bytes"]
        assert sha256(path) == info["compressed_sha256"]

        entry[f"{mate}_path"] = str(path.relative_to(data))
        entry[f"{mate}_bytes"] = info["bytes"]
        entry[f"{mate}_sha256"] = info["compressed_sha256"]
        entry[f"{mate}_uncompressed_sha256"] = \
            info["uncompressed_sha256"]

    inventory.append(entry)

    print(
        f"PASS {run} {row['geo_sample']} "
        f"{row['subject_id']} {row['condition']} "
        f"pairs={result['pairs']:,}",
        flush=True
    )

output = logs / "02.1_fastq_inventory.tsv"
temporary = output.with_suffix(".tsv.partial")

with temporary.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=list(inventory[0]),
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(inventory)

temporary.replace(output)

print("\n=== DATASET AUDIT PASSED ===")
print("Samples:", len(inventory))
print("FASTQ files:", 2 * len(inventory))
print("Read pairs:", sum(r["read_pairs"] for r in inventory))
print("Total reads:", sum(r["total_reads"] for r in inventory))
print("Total bases:", sum(r["total_bases"] for r in inventory))
print("Inventory:", output)
print("Inventory SHA256:", sha256(output))
