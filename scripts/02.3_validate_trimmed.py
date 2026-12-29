import csv
import gzip
import json
import hashlib
import re
import sys
from pathlib import Path

RUN = sys.argv[1]
DATA = Path.home() / "bioinfo_data"
WORK = DATA / "derived/trimmed/task_2.3/pending" / RUN

def require(condition, message):
    if not condition:
        raise ValueError(message)

with open("config/02.1_fastq_inventory.tsv") as f:
    rows = [
        r for r in csv.DictReader(f, delimiter="\t")
        if r["sra_run"] == RUN
    ]

require(len(rows) == 1, "Invalid run")

row = rows[0]
expected = int(row["read_pairs"])
expected_bases = int(row["total_bases"])

report = json.loads(
    (WORK / f"{RUN}.cutadapt.json").read_text()
)

rc = report["read_counts"]
bc = report["basepair_counts"]

require(report["cutadapt_version"] == "5.2", "Version mismatch")
require(report["input"]["paired"], "Not paired-end")
require(rc["input"] == expected, "Input pair count mismatch")
require(bc["input"] == expected_bases, "Input base count mismatch")

for i, mate in enumerate(("R1", "R2"), 1):
    require(
        Path(report["input"][f"path{i}"]) == DATA / row[f"{mate}_path"],
        f"Input {mate} mismatch"
    )

require(
    rc["input"] == rc["output"] + rc["filtered"]["too_short"],
    "Cutadapt count reconciliation failed"
)

paths = [
    WORK / f"{RUN}_{mate}.trimmed.fastq.gz"
    for mate in (1, 2)
]

pattern = re.compile(rb"@" + RUN.encode() + rb"\.([0-9]+)")
quality_pattern = re.compile(rb"[!-~]+")

def read_record(f):
    header = f.readline()

    if not header:
        return None

    sequence = f.readline().rstrip(b"\r\n")
    separator = f.readline()
    quality = f.readline().rstrip(b"\r\n")

    require(separator.startswith(b"+"), "Invalid separator")
    require(35 <= len(sequence) <= 151, "Invalid read length")
    require(len(sequence) == len(quality), "Quality length mismatch")
    require(not sequence.translate(None, b"ACGTN"), "Invalid bases")
    require(quality_pattern.fullmatch(quality), "Invalid quality")

    identifier = header.split()[0]
    match = pattern.fullmatch(identifier)
    require(match is not None, "Invalid spot identifier")

    return int(match.group(1)), len(sequence)

pairs = previous = 0
bases = [0, 0]
minimum = [151, 151]
maximum = [0, 0]

with gzip.open(paths[0], "rb") as r1, \
     gzip.open(paths[1], "rb") as r2:

    while True:
        a = read_record(r1)
        b = read_record(r2)

        if a is None and b is None:
            break

        require(a is not None and b is not None, "Unequal mate counts")
        require(a[0] == b[0], "Mate identifiers differ")
        require(previous < a[0] <= expected, "Invalid spot order")

        previous = a[0]
        pairs += 1

        for i, record in enumerate((a, b)):
            length = record[1]
            bases[i] += length
            minimum[i] = min(minimum[i], length)
            maximum[i] = max(maximum[i], length)

        if pairs % 5_000_000 == 0:
            print(f"Validated {pairs:,} pairs", flush=True)

require(pairs == rc["output"], "Output count mismatch")
require(bases[0] == bc["output_read1"], "R1 base count mismatch")
require(bases[1] == bc["output_read2"], "R2 base count mismatch")
require(sum(bases) == bc["output"], "Total base count mismatch")

pair_retention = 100 * pairs / expected
base_retention = 100 * sum(bases) / expected_bases

result = {
    "status": "PASS" if pair_retention >= 95
              and base_retention >= 80 else "REVIEW",
    "run": RUN,
    "sample": row["geo_sample"],
    "subject": row["subject_id"],
    "condition": row["condition"],
    "input_pairs": expected,
    "output_pairs": pairs,
    "discarded_pairs": expected - pairs,
    "pair_retention_pct": pair_retention,
    "input_bases": expected_bases,
    "output_bases": sum(bases),
    "removed_bases": expected_bases - sum(bases),
    "base_retention_pct": base_retention,
    "mates": {}
}

for i, path in enumerate(paths):
    with path.open("rb") as f:
        checksum = hashlib.file_digest(f, "sha256").hexdigest()

    result["mates"][f"R{i+1}"] = {
        "filename": path.name,
        "reads": pairs,
        "bases": bases[i],
        "min_length": minimum[i],
        "max_length": maximum[i],
        "bytes": path.stat().st_size,
        "sha256": checksum
    }

output = json.dumps(result, indent=2)
(WORK / "validation.json").write_text(output + "\n")
print(output)

sys.exit(0 if result["status"] == "PASS" else 2)
