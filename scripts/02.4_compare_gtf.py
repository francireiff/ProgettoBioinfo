import gzip
import json
import re
from collections import Counter
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
REF = DATA / "references/ensembl116_GRCh38p14"
OUT = DATA / "logs/task_2.4"


def load_gtf(path):
    transcripts = {}
    metadata = {}
    features = Counter()

    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#!"):
                key, value = line[2:].strip().split(" ", 1)
                metadata[key] = value
                continue

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                raise ValueError(f"Invalid record: {path}")

            features[fields[2]] += 1

            if fields[2] != "transcript":
                continue

            attrs = dict(
                re.findall(r'(\w+)\s+"([^"]+)"', fields[8])
            )

            tx = (
                attrs["transcript_id"] + "." +
                attrs["transcript_version"]
            )

            gene = (
                attrs["gene_id"] + "." +
                attrs["gene_version"]
            )

            if tx in transcripts:
                raise ValueError(f"Duplicate transcript: {tx}")

            transcripts[tx] = (
                gene,
                attrs["transcript_biotype"],
                fields[0],
                int(fields[3]),
                int(fields[4]),
                fields[6]
            )

    if metadata.get("genome-build") != "GRCh38.p14":
        raise ValueError("Assembly mismatch")

    if metadata.get("genome-build-accession") != "GCA_000001405.29":
        raise ValueError("Assembly accession mismatch")

    return transcripts, features


print("Reading standard GTF...", flush=True)

standard, standard_features = load_gtf(
    REF / "Homo_sapiens.GRCh38.116.gtf.gz"
)

print("Reading extended GTF...", flush=True)

extended, extended_features = load_gtf(
    REF / "Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz"
)

standard_only = set(standard) - set(extended)
extended_only = set(extended) - set(standard)

conflicts = [
    tx for tx in standard.keys() & extended.keys()
    if standard[tx] != extended[tx]
]

summary = {
    "standard_transcripts": len(standard),
    "extended_transcripts": len(extended),
    "standard_only": len(standard_only),
    "extended_only": len(extended_only),
    "metadata_conflicts": len(conflicts),
    "transcript_annotation_superset": (
        not standard_only and not conflicts
    ),
    "standard_feature_counts": dict(standard_features),
    "extended_feature_counts": dict(extended_features)
}

result = json.dumps(summary, indent=2)

(OUT / "gtf_comparison.json").write_text(result + "\n")

print(result)

if standard_only or conflicts:
    raise SystemExit(1)
