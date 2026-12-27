#!/usr/bin/env python3
"""Build a metadata-only manifest for the eight assignment samples.
Usage: python3 01.3_build_manifest.py --metadata-dir PATH --output-dir PATH
No network calls, sequence files, quantification or statistical fitting.
"""
import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import xml.etree.ElementTree as ET

TARGETS = {
    "GSM8877704": ("08", "pre"), "GSM8877705": ("08", "post"),
    "GSM8877706": ("09", "pre"), "GSM8877707": ("09", "post"),
    "GSM8877708": ("10", "pre"), "GSM8877709": ("10", "post"),
    "GSM8877710": ("11", "pre"), "GSM8877711": ("11", "post"),
}
PROJECT = "PRJNA1243092"
SERIES = "GSE293163"
NA = "NA"
PATTERN = re.compile(
    r"(?P<library>22719X\d+)_(?P<date>\d{8})_(?P<instrument>[^_]+)_"
    r"(?P<run_number>\d+)_(?P<flowcell>[^_]+)_S(?P<sample_number>\d+)_"
    r"L(?P<lane>\d{3})_R(?P<mate>[12])_001\.fastq\.gz"
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def indexed(rows, key):
    index = {}
    for row in rows:
        k = key(row)
        require(k not in index, f"Duplicate key: {k}")
        index[k] = row
    return index


def read_table(path, delimiter):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file, delimiter=delimiter))


def read_soft(path):
    records = {}
    current = None
    with gzip.open(path, "rt", encoding="utf-8") as file:
        for line in file:
            line = line.rstrip("\r\n")
            if line.startswith("^") and " = " in line:
                kind, identifier = line.split(" = ", 1)
                require(identifier not in records, f"Duplicate GEO record: {identifier}")
                current = defaultdict(list)
                records[identifier] = current
            elif line.startswith("!") and " = " in line and current is not None:
                key, value = line.split(" = ", 1)
                current[key].append(value)
    return records


def single(record, key):
    vals = record[key]
    require(len(vals) == 1, f"Expected one value for {key}, got {vals}")
    return vals[0]


def geo_links(record, label):
    return {s.rsplit("/", 1)[-1].split("=")[-1] for s in record["!Sample_relation"]
            if s.startswith(label + ":")}


def external_id(element, namespace):
    matches = [i.text for i in element.findall("IDENTIFIERS/EXTERNAL_ID")
               if i.get("namespace") == namespace]
    require(len(matches) == 1, f"Missing/ambiguous {namespace} ID")
    return matches[0]


def original_files(run, library):
    entries = [f for f in run.findall("SRAFiles/SRAFile")
               if f.get("supertype") == "Original" and f.get("semantic_name") == "fastq"]
    require(len(entries) == 2, f"{run.get('accession')}: expected two original mates")
    parsed = {}
    for file in entries:
        name = file.get("filename", "")
        m = PATTERN.fullmatch(name)
        require(m is not None, f"Unrecognized original FASTQ filename: {name}")
        fields = m.groupdict()
        require(fields["library"] == library, f"Library mismatch: {name}")
        mate = fields.pop("mate")
        require(mate not in parsed, f"Duplicate mate: {name}")
        parsed[mate] = (file, fields)
    require(set(parsed) == {"1", "2"}, "Missing original mate")
    first, info = parsed["1"]
    second, info2 = parsed["2"]
    require(info == info2, "Inconsistent filename fields between mates")
    # These are observed filename tokens, not independently verified run headers.
    proxy = "_".join([info["date"], info["instrument"], info["run_number"],
                      info["flowcell"], "L" + info["lane"]])
    return first, second, info, proxy


def rank(matrix):
    """Exact row elimination: avoids a tolerance-dependent rank decision."""
    a = [[Fraction(x) for x in row] for row in matrix]
    pivot = 0
    for j in range(len(a[0])):
        k = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[pivot], a[k] = a[k], a[pivot]
        scale = a[pivot][j]
        a[pivot] = [v / scale for v in a[pivot]]
        for i in range(len(a)):
            if i != pivot and a[i][j]:
                scale = a[i][j]
                a[i] = [v - scale * w for v, w in zip(a[i], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def write_tsv(path, rows):
    require(bool(rows), f"No rows for {path.name}")
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    p, dest = args.metadata_dir, args.output_dir
    geo = read_soft(p / "GSE293163_family.soft.gz")
    series = geo[SERIES]
    require(any(PROJECT in x for x in series["!Series_relation"]), "GEO project link missing")
    series_samples = set(series["!Series_sample_id"])
    require(set(TARGETS) <= series_samples, "Target GSM absent from GEO series")
    sra_rows = read_table(p / "PRJNA1243092_RunInfo.csv", ",")
    ena_rows = read_table(p / "PRJNA1243092_ENA.tsv", "\t")
    sra = indexed(sra_rows, lambda r:r["Run"])
    ena = indexed(ena_rows, lambda r:r["run_accession"])
    require(set(sra) == set(ena), "Project-level NCBI/ENA run sets differ")
    require(all(r["BioProject"] == PROJECT for r in sra_rows), "Unexpected BioProject")
    require({r["SampleName"] for r in sra_rows} == series_samples,
            "Project-level GEO/SRA sample sets differ")
    packages = list(ET.parse(p / "PRJNA1243092_SRA.xml").getroot())
    by_experiment = indexed(packages, lambda x:x.find("EXPERIMENT").get("accession"))
    archive_runs = {}
    for package in packages:
        runset = package.find("RUN_SET")
        records = runset.findall("RUN")
        require(int(runset.get("runs")) == len(records), "XML run count mismatch")
        for run in records:
            acc = run.get("accession")
            require(acc not in archive_runs, f"Duplicate XML run: {acc}")
            archive_runs[acc] = run
    require(set(archive_runs) == set(sra), "Project-level XML/RunInfo run sets differ")
    bs_root = ET.parse(p / "target_BioSample.xml").getroot()
    biosamples = indexed(bs_root.findall("BioSample"), lambda x:x.get("accession"))
    sample_rows, run_rows = [], []
    for gsm, (subject, condition) in TARGETS.items():
        geo_record = geo[gsm]
        title = single(geo_record, "!Sample_title")
        lib, subject_from_title, cond_from_title, age = title.split()
        require((subject_from_title, cond_from_title.lower(), age) ==
                (subject, condition, "Old"), f"Assignment/GEO discrepancy for {gsm}")
        require(single(geo_record, "!Sample_organism_ch1") == "Homo sapiens",
                f"Unexpected organism for {gsm}")
        require(f"group: {condition.title()} exercise" in
                geo_record["!Sample_characteristics_ch1"], f"GEO group mismatch: {gsm}")
        require(single(geo_record, "!Sample_source_name_ch1") ==
                "peripheral blood mononuclear cells", f"Unexpected tissue: {gsm}")
        preparation = " ".join(geo_record["!Sample_extract_protocol_ch1"])
        require("E7760L" in preparation and "E7400" in preparation,
                f"Unexpected library protocol: {gsm}")
        bs_ids = geo_links(geo_record, "BioSample")
        exp_ids = geo_links(geo_record, "SRA")
        require(len(bs_ids) == 1 and exp_ids, f"Missing GEO links for {gsm}")
        bs = next(iter(bs_ids))
        b = biosamples[bs]
        require(b.findtext("Description/Title") == title, f"BioSample title mismatch: {gsm}")
        b_ids = {x.get("db"):x.text for x in b.findall("Ids/Id")}
        b_attrs = {x.get("attribute_name"):x.text for x in
                   b.findall("Attributes/Attribute")}
        require(b_ids["GEO"] == gsm and b_attrs["group"] == f"{condition.title()} exercise",
                f"BioSample/GEO mismatch: {gsm}")
        require(b_attrs["cell type"] == "peripheral blood mononuclear cells",
                f"BioSample tissue mismatch: {gsm}")
        # Union search prevents silently losing runs that use another alias.
        candidates = [r for r in sra_rows if r["BioSample"] == bs
                      or r["SampleName"] == gsm or r["LibraryName"] == gsm
                      or r["Experiment"] in exp_ids]
        require(candidates, f"No run found: {gsm}")
        require({r["Experiment"] for r in candidates} == exp_ids,
                f"Additional or missing experiments for {gsm}; review manually")
        srs_set, proxies, run_accessions = set(), set(), []
        for r in sorted(candidates, key=lambda x:x["Run"]):
            srr, srx, srs = r["Run"], r["Experiment"], r["Sample"]
            require(r["BioSample"] == bs and r["SampleName"] == gsm
                    and r["LibraryName"] == gsm and b_ids["SRA"] == srs,
                    f"RunInfo identity conflict: {srr}")
            e = ena[srr]
            pairs = {
                "experiment_accession": srx, "sample_accession": bs,
                "secondary_sample_accession": srs, "library_name": gsm,
                "library_layout": r["LibraryLayout"], "instrument_model": r["Model"],
                "base_count": r["bases"], "read_count": r["spots"],
                "study_accession": PROJECT, "secondary_study_accession": r["SRAStudy"],
                "library_source": r["LibrarySource"], "library_strategy": r["LibraryStrategy"],
                "library_selection": r["LibrarySelection"],
            }
            require(all(e[k] == v for k,v in pairs.items()), f"ENA/RunInfo mismatch: {srr}")
            package = by_experiment[srx]
            sample, experiment = package.find("SAMPLE"), package.find("EXPERIMENT")
            require(sample.get("accession") == srs and external_id(sample, "GEO") == gsm
                    and external_id(sample, "BioSample") == bs
                    and sample.findtext("TITLE") == title, f"SRA XML identity mismatch: {srr}")
            require(experiment.findtext("TITLE").split(": ",1)[1].split(";")[0] == title,
                    f"Experiment title mismatch: {srx}")
            require(experiment.find("STUDY_REF").get("accession") == r["SRAStudy"],
                    f"Unexpected study: {srx}")
            require(experiment.find("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT/PAIRED")
                    is not None and r["LibraryLayout"] == "PAIRED",
                    f"Unexpected layout: {srr}")
            require(r["Model"] == "Illumina NovaSeq X" and
                    r["LibraryStrategy"] == "RNA-Seq" and
                    r["LibrarySource"] == "TRANSCRIPTOMIC" and r["LibrarySelection"] == "cDNA",
                    f"Unexpected platform/protocol: {srr}")
            run = archive_runs[srr]
            require(run.find("EXPERIMENT_REF").get("accession") == srx and
                    run.get("total_spots") == r["spots"] and
                    run.get("total_bases") == r["bases"], f"XML run mismatch: {srr}")
            stats = run.findall("Statistics/Read")
            require(len(stats) == 2 and
                    all(x.get("average") == "151" and x.get("count") == r["spots"] for x in stats)
                    and r["spots_with_mates"] == r["spots"] and
                    int(r["bases"]) == 302 * int(r["spots"]),
                    f"Unexpected read statistics: {srr}")
            r1,r2,info,proxy = original_files(run,lib)
            proxies.add(proxy)
            run_accessions.append(srr)
            srs_set.add(srs)
            run_rows.append({
                "geo_sample":gsm, "subject_id":subject, "condition":condition,
                "biosample":bs, "sra_sample":srs, "sra_experiment":srx, "sra_run":srr,
                "sra_study":r["SRAStudy"], "bioproject":PROJECT, "library_name_geo":lib,
                "library_name_sra":r["LibraryName"], "run_alias":run.get("alias"),
                "layout":r["LibraryLayout"], "platform":r["Platform"], "instrument_model":r["Model"],
                "read1_length_bp":stats[0].get("average"), "read2_length_bp":stats[1].get("average"),
                "spots":r["spots"], "bases":r["bases"], "spots_with_mates":r["spots_with_mates"],
                "sra_reported_size_MB":r["size_MB"], "sra_xml_run_bytes":run.get("size"),
                "ena_fastq_pair_bytes":sum(int(x) for x in e["fastq_bytes"].split(";")),
                "original_fastq_pair_bytes":int(r1.get("size"))+int(r2.get("size")),
                "original_R1_filename":r1.get("filename"),"original_R2_filename":r2.get("filename"),
                "original_R1_md5_reported":r1.get("md5"),"original_R2_md5_reported":r2.get("md5"),
                "filename_date_token":info["date"], "filename_instrument_token":info["instrument"],
                "filename_run_number_token":info["run_number"], "filename_flowcell_token":info["flowcell"],
                "filename_lane_token":info["lane"], "filename_sample_number":info["sample_number"],
                "sequencing_batch_proxy":proxy, "sequencing_batch_evidence":"original_filename_inference",
                "ena_run_date":e["run_date"] or NA, "library_prep_batch":NA,
                "sra_consent":r["Consent"], "sra_release_date":r["ReleaseDate"],
            })
        require(len(srs_set) == 1, f"Multiple SRA sample records: {gsm}")
        sample_rows.append({
            "geo_sample":gsm, "subject_id":subject, "condition":condition, "age_group":"older",
            "geo_title":title, "biosample":bs, "sra_sample":next(iter(srs_set)),
            "geo_series":SERIES, "bioproject":PROJECT, "library_name_geo":lib,
            "sra_experiments":";".join(sorted(exp_ids)), "sra_runs":";".join(run_accessions),
            "n_experiments":len(exp_ids), "n_runs":len(run_accessions), "organism":"Homo sapiens",
            "cell_type":"PBMC", "library_strategy":"RNA-Seq", "library_source":"TRANSCRIPTOMIC",
            "library_selection":"cDNA", "rna_enrichment":"rRNA_depletion_E7400",
            "library_prep_kit":"NEBNext_Ultra_II_Directional_E7760L", "layout":"PAIRED",
            "strand_specificity":"directional_declared", "read_orientation":"not_empirically_verified",
            "library_prep_batch":NA, "rna_extraction_batch":NA, "collection_date":NA,
            "sequencing_batch_proxy":";".join(sorted(proxies)),
            "sequencing_batch_evidence":"original_filename_inference",
        })
    require(len(sample_rows) == 8 and len(biosamples) == 8, "Unexpected target sample count")
    pairs = Counter((s["subject_id"],s["condition"]) for s in sample_rows)
    require(len(pairs) == 8 and set(pairs.values()) == {1}, "Incomplete/duplicated pairs")
    require(len({s["biosample"] for s in sample_rows}) == 8, "BioSample duplication")
    require(len({r["sra_run"] for r in run_rows}) == len(run_rows), "Duplicate target run")
    matrix = [[1,int(s["subject_id"]=="09"),int(s["subject_id"]=="10"),
               int(s["subject_id"]=="11"),int(s["condition"]=="post")] for s in sample_rows]
    columns = ["intercept","subject_09","subject_10","subject_11","condition_post"]
    design_rows = [dict(geo_sample=s["geo_sample"], **dict(zip(columns,x)))
                   for s,x in zip(sample_rows,matrix)]
    base_rank = rank(matrix)
    require(base_rank == 5, "Base model not full-rank")
    # A contrast is estimable iff adding it as a new row does not increase rank.
    contrast = [0,0,0,0,1]
    one_sequence_proxy = len({r["sequencing_batch_proxy"] for r in run_rows}) == 1
    summary = {
        "geo_series":SERIES, "bioproject":PROJECT,
        "project_geo_samples":len(series_samples), "project_sra_runs":len(sra),
        "project_sra_experiments":len(packages), "project_ena_runs":len(ena),
        "target_samples":len(sample_rows), "target_biological_subjects":len({s["subject_id"] for s in sample_rows}),
        "target_runs":len(run_rows), "run_counts_per_sample":{s["geo_sample"]:s["n_runs"] for s in sample_rows},
        "total_spots":sum(int(r["spots"]) for r in run_rows),
        "total_bases":sum(int(r["bases"]) for r in run_rows),
        "total_sra_reported_size_MB":sum(int(r["sra_reported_size_MB"]) for r in run_rows),
        "total_sra_xml_run_bytes":sum(int(r["sra_xml_run_bytes"]) for r in run_rows),
        "total_ena_fastq_pair_bytes":sum(int(r["ena_fastq_pair_bytes"]) for r in run_rows),
        "total_original_fastq_pair_bytes":sum(int(r["original_fastq_pair_bytes"]) for r in run_rows),
        "sequencing_batch_proxy_counts":dict(Counter(r["sequencing_batch_proxy"] for r in run_rows)),
        "library_prep_batch_known":0,
        "design_columns":columns, "base_design_rank":base_rank, "base_design_residual_df":8-base_rank,
        "post_pre_contrast":contrast, "contrast_estimable_base_model":rank(matrix+[contrast]) == base_rank,
        "rank_with_constant_sequencing_proxy_indicator":rank([x+[1] for x in matrix]) if one_sequence_proxy else None,
        "hypothetical_rank_if_prep_batch_equals_condition":rank([x+[x[-1]] for x in matrix]),
        "note":"No expression data used. Unknown preparation batch remains a limitation. Filename proxy is not a verified instrument log.",
    }
    dest.mkdir(parents=True,exist_ok=True)
    write_tsv(dest/"01.3_sample_manifest.tsv",sample_rows)
    write_tsv(dest/"01.3_run_manifest.tsv",run_rows)
    write_tsv(dest/"01.3_design_matrix.tsv",design_rows)
    (dest/"01.3_manifest_validation.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
