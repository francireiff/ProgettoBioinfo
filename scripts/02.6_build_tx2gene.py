import csv
import gzip
import hashlib
import json
import math
import re
import tempfile
from collections import defaultdict
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
REF = DATA / "references/ensembl116_GRCh38p14"
GTF = REF / "Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gtf.gz"

REFERENCE = DATA / "logs/task_2.4/extended/transcript_inventory.tsv"
INVENTORY = Path("config/02.5_quantification_inventory.tsv")
GROUPS = Path("results/02.4_identical_sequence_groups.tsv")

OUT = DATA / "derived/gene_level/task_2.6/tx2gene"


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def write_tsv(path, columns, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(
            f, delimiter="\t", lineterminator="\n"
        )
        writer.writerow(columns)
        writer.writerows(rows)


require(not OUT.exists(), f"Output already exists: {OUT}")

print("=== INPUT INTEGRITY ===", flush=True)

require(
    sha256(GTF) ==
    "ef38b04cde03949d3b6a965575f1cad7861098ef029e7e8ed35c84debcaf13b8",
    "GTF checksum mismatch"
)

require(
    sha256(INVENTORY) ==
    "fc93335d8429a3274d16bcfaa91888c8cc9fe69e194a379fde80ee02370b0bc5",
    "Quantification inventory checksum mismatch"
)

print("GTF and quantification inventory: PASS")

print("=== REFERENCE TRANSCRIPTS ===", flush=True)

reference = {}

with REFERENCE.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        tx = row["transcript_id"]

        require(tx not in reference, f"Duplicate reference ID: {tx}")

        reference[tx] = (
            row["gene_id"],
            int(row["length"])
        )

require(len(reference) == 669547, "Unexpected reference size")

short = {
    tx for tx, (_, length) in reference.items()
    if length < 31
}

require(len(short) == 65, "Unexpected sub-k transcript count")

print("Reference transcripts:", len(reference))
print("Sub-k transcripts:", len(short))

print("=== PARSING EXTENDED GTF ===", flush=True)

annotation = {}
genome_build = None

with gzip.open(GTF, "rt") as f:
    for line in f:

        if line.startswith("#!genome-build "):
            genome_build = line.strip().split()[1]

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t", 8)

        if fields[2] != "transcript":
            continue

        attrs = dict(
            re.findall(r'(\w+) "([^"]*)";', fields[8])
        )

        tx = (
            attrs["transcript_id"] + "." +
            attrs["transcript_version"]
        )

        gene = attrs["gene_id"]

        gene_versioned = (
            gene + "." + attrs["gene_version"]
        )

        require(
            re.fullmatch(r"ENST[0-9]+\.[0-9]+", tx),
            f"Unexpected transcript ID: {tx}"
        )

        require(
            re.fullmatch(r"ENSG[0-9]+", gene),
            f"Unexpected gene ID: {gene}"
        )

        require(tx not in annotation, f"Duplicate GTF transcript: {tx}")

        annotation[tx] = (gene_versioned, gene)

require(genome_build == "GRCh38.p14", "Unexpected assembly")
require(len(annotation) == 670670, "Unexpected GTF size")

missing = reference.keys() - annotation.keys()
gtf_only = annotation.keys() - reference.keys()

print("GTF transcripts:", len(annotation))
print("Reference transcripts missing from GTF:", len(missing))
print("GTF-only transcripts:", len(gtf_only))

require(not missing, f"Missing transcripts: {sorted(missing)[:10]}")

print("=== GENE MAPPING VALIDATION ===")

mapping = {}
gene_versions = defaultdict(set)

for tx, (expected_gene, length) in reference.items():

    gene_versioned, gene_stable = annotation[tx]

    require(
        gene_versioned == expected_gene,
        f"Gene association mismatch: {tx}"
    )

    mapping[tx] = gene_stable
    gene_versions[gene_stable].add(gene_versioned)

collisions = {
    gene: versions
    for gene, versions in gene_versions.items()
    if len(versions) > 1
}

print("Mapped transcripts:", len(mapping))
print("Stable genes:", len(gene_versions))
print("Gene-version collisions:", len(collisions))

require(
    not collisions,
    f"Gene version collisions: {list(collisions.items())[:10]}"
)

print("=== IDENTICAL SEQUENCE GROUPS ===")

groups = defaultdict(set)
tx_group = {}

with GROUPS.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):

        tx = row["transcript_id"]
        group = row["group"]

        require(tx in mapping, f"Unknown group member: {tx}")
        require(tx not in tx_group, f"Repeated group member: {tx}")

        require(
            row["gene_id"] == annotation[tx][0],
            f"Duplicate-group gene mismatch: {tx}"
        )

        tx_group[tx] = group
        groups[group].add(tx)

require(len(groups) == 10917, "Unexpected group count")
require(len(tx_group) == 26693, "Unexpected group membership")

cross_gene_groups = {
    group
    for group, members in groups.items()
    if len({mapping[tx] for tx in members}) > 1
}

print("Identical sequence groups:", len(groups))
print("Transcripts in identical groups:", len(tx_group))
print("Cross-gene identical groups:", len(cross_gene_groups))

print("=== QUANTIFICATION MAPPING AUDIT ===", flush=True)

with INVENTORY.open() as f:
    samples = list(csv.DictReader(f, delimiter="\t"))

require(len(samples) == 8, "Unexpected sample count")

require(
    {(row["subject_id"], row["condition"]) for row in samples}
    == {
        (subject, condition)
        for subject in ("08", "09", "10", "11")
        for condition in ("pre", "post")
    },
    "Unexpected biological design"
)

require(
    len({row["sra_run"] for row in samples}) == 8,
    "Duplicate runs"
)

require(
    len({row["geo_sample"] for row in samples}) == 8,
    "Duplicate samples"
)

audit = []

for row in samples:

    run = row["sra_run"]
    path = DATA / row["quant_sf_path"]

    require(row["status"] == "PASS", f"Unvalidated run: {run}")
    require(path.stat().st_size == int(row["quant_sf_bytes"]),
            f"Size mismatch: {run}")
    require(sha256(path) == row["quant_sf_sha256"],
            f"Checksum mismatch: {run}")

    observed = set()
    lost_counts = []
    lost_tpm = []
    short_zero = 0

    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")

        require(
            reader.fieldnames ==
            ["Name", "Length", "EffectiveLength", "TPM", "NumReads"],
            f"Unexpected quant.sf columns: {run}"
        )

        for record in reader:

            tx = record["Name"]
            require(tx not in observed, f"Duplicate quant ID: {tx}")
            observed.add(tx)

            count = float(record["NumReads"])
            tpm = float(record["TPM"])

            if tx not in mapping:
                lost_counts.append(count)
                lost_tpm.append(tpm)

            if tx in short:
                require(count == 0 and tpm == 0,
                        f"Nonzero abundance for sub-k transcript: {tx}")
                short_zero += 1

    unmapped = observed - mapping.keys()
    absent = mapping.keys() - observed

    print(
        run,
        f"transcripts={len(observed)}",
        f"unmapped={len(unmapped)}",
        f"absent={len(absent)}",
        f"lost_counts={math.fsum(lost_counts):.6f}",
        f"lost_TPM={math.fsum(lost_tpm):.6f}",
        flush=True
    )

    require(not unmapped and not absent, f"Mapping mismatch: {run}")
    require(short_zero == 65, f"Sub-k transcript mismatch: {run}")

    audit.append([
        run,
        row["geo_sample"],
        row["subject_id"],
        row["condition"],
        len(observed),
        len(observed & mapping.keys()),
        len(unmapped),
        len(absent),
        math.fsum(lost_counts),
        math.fsum(lost_tpm),
        short_zero,
        "PASS"
    ])

print("=== WRITING VALIDATED MAPPING ===", flush=True)

OUT.parent.mkdir(parents=True, exist_ok=True)

work = Path(tempfile.mkdtemp(
    prefix=".tx2gene_pending.",
    dir=OUT.parent
))

write_tsv(
    work / "tx2gene.tsv",
    ["transcript_id", "gene_id"],
    ((tx, mapping[tx]) for tx in sorted(mapping))
)

write_tsv(
    work / "transcript_gene_provenance.tsv",
    [
        "transcript_id",
        "gene_id_versioned",
        "gene_id_stable",
        "reference_length",
        "sub_k",
        "identical_sequence_group",
        "cross_gene_identical_group"
    ],
    (
        (
            tx,
            annotation[tx][0],
            mapping[tx],
            reference[tx][1],
            int(tx in short),
            tx_group.get(tx, ""),
            int(tx_group.get(tx) in cross_gene_groups)
        )
        for tx in sorted(mapping)
    )
)

write_tsv(
    work / "mapping_audit.tsv",
    [
        "run", "sample", "subject", "condition",
        "transcripts", "mapped", "unmapped", "absent",
        "lost_counts", "lost_tpm", "sub_k_zero", "status"
    ],
    audit
)

summary = {
    "status": "PASS",
    "assembly": genome_build,
    "ensembl_release": 116,
    "gtf_sha256": sha256(GTF),
    "reference_inventory_sha256": sha256(REFERENCE),
    "quantification_inventory_sha256": sha256(INVENTORY),
    "identical_groups_sha256": sha256(GROUPS),
    "gtf_transcripts": len(annotation),
    "gtf_only_transcripts": len(gtf_only),
    "mapped_transcripts": len(mapping),
    "stable_genes": len(gene_versions),
    "mapping_coverage_pct": 100.0,
    "gene_version_collisions": len(collisions),
    "sub_k_transcripts": len(short),
    "identical_sequence_groups": len(groups),
    "transcripts_in_identical_groups": len(tx_group),
    "cross_gene_identical_groups": len(cross_gene_groups),
    "validated_samples": len(audit)
}

(work / "summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

with (work / "SHA256SUMS").open("w") as f:
    for path in sorted(work.iterdir()):
        if path.name != "SHA256SUMS":
            f.write(f"{sha256(path)}  {path.name}\n")

work.rename(OUT)

print(json.dumps(summary, indent=2))
print("Output:", OUT)
print("=== TX2GENE VALIDATION PASSED ===")
