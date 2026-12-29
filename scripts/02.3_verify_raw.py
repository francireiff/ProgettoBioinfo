import csv
import hashlib
from pathlib import Path

data = Path.home() / "bioinfo_data"
inventory = Path("config/02.1_fastq_inventory.tsv")

with inventory.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

if len(rows) != 8:
    raise ValueError("Unexpected inventory size")

verified = 0

for row in rows:
    for mate in ("R1", "R2"):
        path = data / row[f"{mate}_path"]
        expected = row[f"{mate}_sha256"]

        with path.open("rb") as f:
            observed = hashlib.file_digest(f, "sha256").hexdigest()

        if observed != expected:
            raise ValueError(f"Checksum mismatch: {path}")

        verified += 1
        print(f"PASS\t{path.name}\t{observed}", flush=True)

print(f"Verified raw FASTQ files: {verified}/16")
