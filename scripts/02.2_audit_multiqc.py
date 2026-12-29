import csv
from pathlib import Path
from decimal import Decimal

data = Path.home() / "bioinfo_data"
inventory = Path("config/02.1_fastq_inventory.tsv")
report = (
    data / "derived/qc/task_2.2/multiqc"
    / "multiqc_report_data/multiqc_fastqc.txt"
)

with inventory.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

expected = {}

for row in rows:
    for mate in ("R1", "R2"):
        name = Path(row[f"{mate}_path"]).name
        name = name.removesuffix(".fastq.gz")
        expected[name] = int(row["read_pairs"])

with report.open() as f:
    results = list(csv.DictReader(f, delimiter="\t"))

actual = {
    row["Sample"]: Decimal(row["Total Sequences"])
    for row in results
}

assert len(expected) == 16
assert len(results) == len(actual) == 16
assert set(expected) == set(actual), "Sample identity mismatch"

print("Sample\tExpected\tObserved\tStatus")

for name, count in expected.items():
    observed = actual[name]
    assert observed == count, f"Count mismatch: {name}"
    print(f"{name}\t{count}\t{int(observed)}\tPASS")

print("\n=== MULTIQC AUDIT PASSED ===")
print("FASTQ reports:", len(actual))
print("Expected reads:", sum(expected.values()))
print("Observed reads:", sum(actual.values()))
