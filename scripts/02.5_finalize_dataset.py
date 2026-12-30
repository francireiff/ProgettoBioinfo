import csv
import hashlib
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
ROOT = DATA / "derived/quantification/task_2.5"
LOG = DATA / "logs/task_2.5"

pending = ROOT / "pending"
validated = ROOT / "validated"

with (LOG / "02.5_quantification_audit.tsv").open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 8
assert len({r["sra_run"] for r in rows}) == 8
assert not validated.exists()

for row in rows:
    run = row["sra_run"]

    assert row["status"] == "PASS"

    path = pending / run / "quant/quant.sf"

    assert path == DATA / row["quant_sf_path"]

    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()

    assert digest == row["quant_sf_sha256"]

print("Pre-promotion integrity: PASS")

pending.rename(validated)

for row in rows:
    path = validated / row["sra_run"] / "quant/quant.sf"

    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()

    assert digest == row["quant_sf_sha256"]

    row["quant_sf_path"] = str(path.relative_to(DATA))

    print("PASS", row["sra_run"])

output = LOG / "02.5_quantification_inventory.tsv"

with output.open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]),
        delimiter="\t", lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(rows)

print("Final inventory:", output)
print("=== DATASET FINALIZATION PASSED ===")
