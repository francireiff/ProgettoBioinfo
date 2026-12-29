import csv
import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path

manifest = Path(sys.argv[1])
run = sys.argv[2]
fastq_dir = Path(sys.argv[3])
archive = Path(sys.argv[4])

start = time.monotonic()

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha256_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

with manifest.open(encoding="utf-8-sig") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

matches = [row for row in rows if row["sra_run"] == run]
require(len(matches) == 1, "Run not uniquely identified")

row = matches[0]
require(row["layout"] == "PAIRED", "Unexpected layout")

expected_pairs = int(row["spots_with_mates"])
expected_bases = int(row["bases"])

require(
    expected_pairs == int(row["spots"]),
    "Unpaired spots expected in manifest"
)

length1 = int(row["read1_length_bp"])
length2 = int(row["read2_length_bp"])

r1 = fastq_dir / f"{run}_1.fastq.gz"
r2 = fastq_dir / f"{run}_2.fastq.gz"

sequence_pattern = re.compile(rb"[ACGTRYSWKMBDHVN]+", re.I)
quality_pattern = re.compile(rb"[!-~]+")

hash1 = hashlib.sha256()
hash2 = hashlib.sha256()

def validate_record(handle, expected_id, mate, length, digest):
    lines = [handle.readline() for _ in range(4)]

    require(
        all(line.endswith(b"\n") for line in lines),
        f"Incomplete FASTQ record: {expected_id!r}, mate {mate}"
    )

    header, sequence, separator, quality = [
        line[:-1] for line in lines
    ]

    token = header.split(maxsplit=1)[0]
    mate_id = expected_id + b"/" + str(mate).encode()

    require(
        token in (expected_id, mate_id),
        f"Unexpected identifier: {header!r}"
    )

    require(
        separator.startswith(b"+"),
        f"Invalid FASTQ separator: {expected_id!r}"
    )

    require(
        separator[1:] in (b"", header[1:], token[1:]),
        f"Invalid repeated identifier: {expected_id!r}"
    )

    require(
        len(sequence) == len(quality) == length,
        f"Invalid sequence or quality length: {expected_id!r}"
    )

    require(
        sequence_pattern.fullmatch(sequence) is not None,
        f"Invalid nucleotide sequence: {expected_id!r}"
    )

    require(
        quality_pattern.fullmatch(quality) is not None,
        f"Invalid quality encoding: {expected_id!r}"
    )

    digest.update(b"".join(lines))
    return len(sequence), header

bases = 0
first_headers = []

with gzip.open(r1, "rb") as f1, gzip.open(r2, "rb") as f2:

    for spot in range(1, expected_pairs + 1):
        expected_id = f"@{run}.{spot}".encode()

        b1, h1 = validate_record(
            f1, expected_id, 1, length1, hash1
        )
        b2, h2 = validate_record(
            f2, expected_id, 2, length2, hash2
        )

        bases += b1 + b2

        if spot == 1:
            first_headers = [h1.decode(), h2.decode()]
            print(first_headers, file=sys.stderr)

        if spot % 5_000_000 == 0:
            print(
                f"Validated {spot:,}/{expected_pairs:,} pairs",
                file=sys.stderr,
                flush=True
            )

    require(not f1.readline(), "Extra records in R1")
    require(not f2.readline(), "Extra records in R2")

require(bases == expected_bases, "Total base count mismatch")

result = {
    "status": "PASS",
    "run": run,
    "sample": row["geo_sample"],
    "subject": row["subject_id"],
    "condition": row["condition"],
    "pairs": expected_pairs,
    "total_reads": expected_pairs * 2,
    "total_bases": bases,
    "first_headers": first_headers,
    "manifest_sha256": sha256_file(manifest),
    "archive": {
        "filename": archive.name,
        "bytes": archive.stat().st_size,
        "sha256": sha256_file(archive)
    },
    "R1": {
        "filename": r1.name,
        "bytes": r1.stat().st_size,
        "compressed_sha256": sha256_file(r1),
        "uncompressed_sha256": hash1.hexdigest()
    },
    "R2": {
        "filename": r2.name,
        "bytes": r2.stat().st_size,
        "compressed_sha256": sha256_file(r2),
        "uncompressed_sha256": hash2.hexdigest()
    },
    "validation_seconds": round(time.monotonic() - start, 2)
}

print(json.dumps(result, indent=2))
