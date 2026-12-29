import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

REF = Path.home() / "bioinfo_data/references/ensembl116_GRCh38p14"
parser = argparse.ArgumentParser()
parser.add_argument("--extended-gtf", action="store_true")
args = parser.parse_args()

OUT = Path.home() / "bioinfo_data/logs/task_2.4"

if args.extended_gtf:
    OUT = OUT / "extended"

OUT.mkdir(parents=True, exist_ok=True)

CDNA = REF / "Homo_sapiens.GRCh38.cdna.all.fa.gz"
NCRNA = REF / "Homo_sapiens.GRCh38.ncrna.fa.gz"
GTF = REF / (
    "Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz"
    if args.extended_gtf
    else "Homo_sapiens.GRCh38.116.gtf.gz"
)
GENOME = REF / "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"


def fasta_records(path):
    header = None
    sequence = []

    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence).upper()

                header = line[1:]
                sequence = []
            else:
                sequence.append(line)

        if header is not None:
            yield header, "".join(sequence).upper()


print("=== GENOME VALIDATION ===", flush=True)

contigs = {}
current = None
length = 0


def register_contig(name, observed, expected):
    if name in contigs:
        raise ValueError(f"Duplicate genomic identifier: {name}")

    if observed != expected:
        raise ValueError(f"Unexpected contig length: {name}")

    contigs[name] = observed


with gzip.open(GENOME, "rt") as f:
    for line in f:
        if line.startswith(">"):
            if current is not None:
                register_contig(current, length, expected)

            fields = line[1:].split()
            current = fields[0]
            location = fields[2].split(":")

            if location[1] != "GRCh38":
                raise ValueError("Unexpected genome assembly")

            if location[2] != current:
                raise ValueError("Contig identifier mismatch")

            expected = int(location[4]) - int(location[3]) + 1
            length = 0
        else:
            length += len(line.strip())

if current is not None:
    register_contig(current, length, expected)

print("Genomic sequences:", len(contigs))
print("Genomic bases:", sum(contigs.values()))


print("\n=== GTF VALIDATION ===", flush=True)

annotation = {}
metadata = {}

with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#!"):
            key, value = line[2:].strip().split(" ", 1)
            metadata[key] = value
            continue

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            raise ValueError("Invalid GTF record")

        if fields[2] != "transcript":
            continue

        attrs = dict(re.findall(r'(\w+)\s+"([^"]+)"', fields[8]))

        tx = attrs["transcript_id"] + "." + attrs["transcript_version"]
        gene = attrs["gene_id"] + "." + attrs["gene_version"]

        if tx in annotation:
            raise ValueError(f"Duplicate GTF transcript: {tx}")

        annotation[tx] = (
            gene,
            attrs["transcript_biotype"],
            fields[0],
            int(fields[3]),
            int(fields[4]),
            fields[6]
        )

if metadata.get("genome-build") != "GRCh38.p14":
    raise ValueError("Unexpected GTF assembly")

if metadata.get("genome-build-accession") != "GCA_000001405.29":
    raise ValueError("Unexpected assembly accession")

print("GTF transcripts:", len(annotation))
print("GTF genes:", len({v[0] for v in annotation.values()}))
print("Assembly:", metadata["genome-build"])


print("\n=== TRANSCRIPT FASTA VALIDATION ===", flush=True)

transcripts = {}
sequence_groups = defaultdict(list)
source_counts = Counter()
biotypes = Counter()
outside_primary = Counter()
mismatches = []

for source, path in (("cdna", CDNA), ("ncrna", NCRNA)):
    for header, sequence in fasta_records(path):
        fields = header.split()
        tx = fields[0]

        if not re.fullmatch(r"ENST\d+\.\d+", tx):
            raise ValueError(f"Unexpected transcript ID: {tx}")

        if tx in transcripts:
            raise ValueError(f"Duplicate FASTA identifier: {tx}")

        if not sequence or not re.fullmatch(
            r"[ACGTRYSWKMBDHVN]+", sequence
        ):
            raise ValueError(f"Invalid sequence: {tx}")

        attrs = dict(
            item.split(":", 1)
            for item in fields[3:]
            if ":" in item
        )

        location = fields[2].split(":")
        _, assembly, contig, start, end, strand = location

        if assembly != "GRCh38":
            raise ValueError(f"Unexpected assembly: {tx}")

        gene = attrs["gene"]
        biotype = attrs["transcript_biotype"]

        fasta_metadata = (
            gene,
            biotype,
            contig,
            int(start),
            int(end),
            {"1": "+", "-1": "-"}[strand]
        )

        if tx in annotation and fasta_metadata != annotation[tx]:
            mismatches.append(tx)

        digest = hashlib.sha256(sequence.encode()).hexdigest()

        transcripts[tx] = (
            source,
            gene,
            biotype,
            contig,
            len(sequence),
            digest
        )

        sequence_groups[digest].append(tx)
        source_counts[source] += 1
        biotypes[biotype] += 1

        if contig not in contigs:
            outside_primary[contig] += 1

    print(source, source_counts[source], "transcripts")

fasta_only = set(transcripts) - set(annotation)
gtf_only = set(annotation) - set(transcripts)

duplicate_groups = [
    group for group in sequence_groups.values()
    if len(group) > 1
]

cross_gene_groups = sum(
    len({transcripts[tx][1] for tx in group}) > 1
    for group in duplicate_groups
)


print("\n=== WRITING VALIDATION EVIDENCE ===")

with (OUT / "transcript_inventory.tsv").open("w") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow([
        "transcript_id", "source", "gene_id", "biotype",
        "contig", "length", "sequence_sha256"
    ])

    for tx, values in sorted(transcripts.items()):
        writer.writerow([tx, *values])

with (OUT / "identical_sequence_groups.tsv").open("w") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["group", "transcript_id", "gene_id"])

    for number, group in enumerate(duplicate_groups, 1):
        for tx in group:
            writer.writerow([number, tx, transcripts[tx][1]])

with (OUT / "reference_discrepancies.tsv").open("w") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["category", "transcript_id"])

    for category, ids in (
        ("FASTA_only", fasta_only),
        ("GTF_only", gtf_only),
        ("metadata_mismatch", mismatches)
    ):
        for tx in sorted(ids):
            writer.writerow([category, tx])

summary = {
    "assembly": metadata["genome-build"],
    "assembly_accession": metadata["genome-build-accession"],
    "genomic_sequences": len(contigs),
    "genomic_bases": sum(contigs.values()),
    "cdna_transcripts": source_counts["cdna"],
    "ncrna_transcripts": source_counts["ncrna"],
    "total_fasta_transcripts": len(transcripts),
    "gtf_transcripts": len(annotation),
    "fasta_only": len(fasta_only),
    "gtf_only": len(gtf_only),
    "metadata_mismatches": len(mismatches),
    "gtf_only_biotypes": dict(Counter(
        annotation[tx][1] for tx in gtf_only
    )),
    "unique_sequence_hashes": len(sequence_groups),
    "identical_sequence_groups": len(duplicate_groups),
    "transcripts_in_identical_groups": sum(
        len(g) for g in duplicate_groups
    ),
    "identical_groups_across_genes": cross_gene_groups,
    "transcripts_outside_primary_assembly": sum(
        outside_primary.values()
    ),
    "regions_outside_primary_assembly": len(outside_primary),
    "transcript_biotypes": dict(biotypes),
    "transcript_genome_id_collisions": len(
        set(transcripts) & set(contigs)
    )
}

summary["status"] = (
    "REVIEW_REQUIRED"
    if fasta_only or gtf_only or mismatches
    or summary["transcript_genome_id_collisions"]
    else "PASS"
)

result = json.dumps(summary, indent=2)

(OUT / "reference_validation.json").write_text(result + "\n")

print("\n=== VALIDATION SUMMARY ===")
print(result)

if summary["status"] != "PASS":
    raise SystemExit(1)
