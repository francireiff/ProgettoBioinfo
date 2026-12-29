#!/usr/bin/env python3
"""Audit the exported task 2.3 evidence and generate two TSVs.
Usage: python3 02.3_audit_trimming.py EVIDENCE.zip OUTPUT_DIRECTORY
The inventory targets the validated directory, to be promoted locally after review.
"""
import csv
import hashlib
import io
import json
import re
import sys
import zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path

RAW_SHA = "cb47d9415b58ad573dcaabca7d1c9362aa04a78e2609cf191127661c2d22e46e"
OPTIONS = ["-j", "6", "-a", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
           "-A", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", "-O", "5",
           "-e", "0.1", "--no-indels", "--minimum-length", "35",
           "--pair-filter=any", "--compression-level=1"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tsv(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t"))


def fastqc(blob):
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        require(archive.testzip() is None, "FastQC ZIP CRC error")
        names = [s for s in archive.namelist() if s.endswith("/fastqc_data.txt")]
        require(len(names) == 1, "Invalid FastQC data file")
        lines = archive.read(names[0]).decode().splitlines()
    require(lines[0] == "##FastQC\t0.13.0", "Unexpected FastQC version")
    modules = {}
    current = None
    for line in lines[1:]:
        if line == ">>END_MODULE":
            current = None
        elif line.startswith(">>"):
            name, status = line[2:].split("\t")
            current = {"status": status, "header": [], "rows": []}
            modules[name] = current
        elif current is not None:
            current["header" if line.startswith("#") else "rows"].append(line.lstrip("#").split("\t"))
    basic = dict(modules["Basic Statistics"]["rows"])
    q = modules["Per base sequence quality"]["rows"]
    scores = modules["Per sequence quality scores"]["rows"]
    count = int(basic["Total Sequences"])
    require(sum(Decimal(r[1]) for r in scores) == count, "Score count mismatch")
    lengths = modules["Sequence Length Distribution"]["rows"]
    require(sum(Decimal(r[1]) for r in lengths) == count, "Length count mismatch")
    ad = modules["Adapter Content"]
    adapters = {name: max(float(r[i]) for r in ad["rows"])
                for i, name in enumerate(ad["header"][0][1:], 1)}
    over = modules["Overrepresented sequences"]["rows"]
    return {
        "filename": basic["Filename"], "reads": count, "length_range": basic["Sequence length"],
        "gc_pct": int(basic["%GC"]), "min_mean_q": min(float(r[1]) for r in q),
        "last_bin": q[-1][0], "last_mean_q": float(q[-1][1]), "last_q10": float(q[-1][5]),
        "q_lt20_pct": 100 * sum(float(r[1]) for r in scores if int(r[0]) < 20) / count,
        "q_lt30_pct": 100 * sum(float(r[1]) for r in scores if int(r[0]) < 30) / count,
        "duplicate_pct": 100 - float(modules["Sequence Duplication Levels"]["header"][0][1]),
        "max_n_pct": max(float(r[1]) for r in modules["Per base N content"]["rows"]),
        "universal_pct": adapters["Illumina Universal Adapter"],
        "max_any_adapter_pct": max(adapters.values()),
        "polyg_pct": adapters["PolyG"], "polya_pct": adapters["PolyA"],
        "overrep_polyg_pct": sum(float(r[2]) for r in over if set(r[0]) == {"G"}),
        "overrep_entries": len(over),
        **{name.lower().replace(" ", "_"): m["status"] for name, m in modules.items()},
    }


def write_tsv(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    source, output = map(Path, sys.argv[1:])
    inventory, comparison = [], []
    with zipfile.ZipFile(source) as z:
        require(z.testzip() is None, "Outer archive CRC error")
        require(len(z.namelist()) == len(set(z.namelist())), "Duplicate archive paths")
        raw = z.read("config/02.1_fastq_inventory.tsv")
        require(hashlib.sha256(raw).hexdigest() == RAW_SHA, "Original inventory checksum mismatch")
        rows = tsv(raw)
        require(len(rows) == len({r["sra_run"] for r in rows}) == 8, "Unexpected input libraries")
        require(set((r["subject_id"], r["condition"]) for r in rows) ==
                {(s, c) for s in ("08", "09", "10", "11") for c in ("pre", "post")}, "Paired design mismatch")
        expected = {group: len([n for n in z.namelist() if n.startswith(group + "/")]) for group in
                    ("validation", "cutadapt", "fastqc_before", "fastqc_after")}
        require(expected == {"validation": 8, "cutadapt": 8, "fastqc_before": 16, "fastqc_after": 16}, "Incomplete evidence")
        raw_log = z.read("logs/raw_integrity.log").decode().splitlines()
        observed = [l.split("\t")[1:] for l in raw_log if l.startswith("PASS\t")]
        expected_raw = {Path(r[f"{m}_path"]).name: r[f"{m}_sha256"] for r in rows for m in ("R1", "R2")}
        require(len(observed) == 16 and dict(observed) == expected_raw, "Raw checksum log mismatch")
        mq = tsv(z.read("multiqc/multiqc_report_data/multiqc_fastqc.txt"))
        mq_by = {r["Filename"]: r for r in mq}
        require(len(mq) == len(mq_by) == 16, "MultiQC reports missing or duplicated")
        for row in rows:
            run = row["sra_run"]
            v = json.loads(z.read(f"validation/{run}.json"))
            j = json.loads(z.read(f"cutadapt/{run}.cutadapt.json"))
            rc, bc = j["read_counts"], j["basepair_counts"]
            n, b = int(row["read_pairs"]), int(row["total_bases"])
            kept, kept_b = rc["output"], bc["output"]
            require(v["status"] == "PASS" and v["run"] == run and v["sample"] == row["geo_sample"]
                    and v["subject"] == row["subject_id"] and v["condition"] == row["condition"], "Validation identity mismatch")
            require(j["cutadapt_version"] == "5.2" and j["input"]["paired"], "Cutadapt metadata mismatch")
            args = j["command_line_arguments"]
            require(args[:len(OPTIONS)] == OPTIONS and len(args) == len(OPTIONS)+8, "Unexpected Cutadapt options")
            rest = args[len(OPTIONS):]
            require(rest[0::2][:3] == ["--json", "-o", "-p"], "Unexpected outputs")
            require(Path(rest[1]).name == f"{run}.cutadapt.json", "JSON path mismatch")
            require(n == rc["input"] == v["input_pairs"] and b == bc["input"] == v["input_bases"] == n*302, "Input totals mismatch")
            require(kept == v["output_pairs"] and n-kept == v["discarded_pairs"] == rc["filtered"]["too_short"]
                    and all(not x for k,x in rc["filtered"].items() if k != "too_short"), "Output pair accounting mismatch")
            require(kept_b == v["output_bases"] == bc["output_read1"]+bc["output_read2"]
                    and b-kept_b == v["removed_bases"], "Output base accounting mismatch")
            pr, br = 100*kept/n, 100*kept_b/b
            require(abs(pr-v["pair_retention_pct"])<1e-8 and abs(br-v["base_retention_pct"])<1e-8
                    and pr>=95 and br>=80, "Retention threshold mismatch")
            item = {"geo_sample": row["geo_sample"], "subject_id": row["subject_id"], "condition": row["condition"],
                    "sra_run": run, "input_pairs": n, "read_pairs": kept, "discarded_pairs": n-kept,
                    "total_reads": kept*2, "input_bases": b, "total_bases": kept_b, "removed_bases": b-kept_b,
                    "pair_retention_pct": pr, "base_retention_pct": br}
            for i, mate in enumerate(("R1", "R2"), 1):
                m = v["mates"][mate]
                name = f"{run}_{i}.trimmed.fastq.gz"
                raw_name = Path(row[f"{mate}_path"]).name
                require(m["filename"] == name and m["reads"] == kept and m["bases"] == bc[f"output_read{i}"]
                        and 35 <= m["min_length"] <= m["max_length"] <=151 and m["bytes"]>0
                        and re.fullmatch(r"[a-f0-9]{64}", m["sha256"]), "Invalid mate validation")
                require(Path(j["input"][f"path{i}"]).as_posix().endswith("/"+row[f"{mate}_path"])
                        and args[-3+i] == j["input"][f"path{i}"] and Path(rest[2*i+1]).name == name
                        and bc[f"input_read{i}"] == n*151, "Input/output path mismatch")
                before = fastqc(z.read(f"fastqc_before/{run}_{i}_fastqc.zip"))
                after = fastqc(z.read(f"fastqc_after/{run}_{i}.trimmed_fastqc.zip"))
                require(before["filename"] == raw_name and before["reads"] == n and after["filename"] == name
                        and after["reads"] == kept and after["length_range"] == f'{m["min_length"]}-{m["max_length"]}', "FastQC mismatch")
                require(Decimal(mq_by[name]["Total Sequences"]) == kept and mq_by[name]["Sample"] == f"{run}_{i}", "MultiQC identity/count mismatch")
                require(after["max_any_adapter_pct"]<=5, "Residual adapter threshold exceeded")
                item.update({f"{mate}_path": f"derived/trimmed/task_2.3/validated/{run}/{name}",
                             f"{mate}_bytes": m["bytes"], f"{mate}_sha256": m["sha256"],
                             f"{mate}_bases": m["bases"], f"{mate}_min_length": m["min_length"],
                             f"{mate}_max_length": m["max_length"]})
                comparison.append({"geo_sample": row["geo_sample"], "subject_id": row["subject_id"], "condition": row["condition"],
                                   "run": run, "mate": mate, "cutadapt_adapter_read_pct": 100*rc[f"read{i}_with_adapter"]/n,
                                   "mean_length_after": m["bases"]/kept,
                                   **{f"before_{k}": val for k,val in before.items()},
                                   **{f"after_{k}": val for k,val in after.items()}})
            inventory.append(item)
    for subject in ("08", "09", "10", "11"):
        a,b = [r for r in inventory if r["subject_id"] == subject]
        require(abs(a["pair_retention_pct"]-b["pair_retention_pct"])<=2 and
                abs(a["base_retention_pct"]-b["base_retention_pct"])<=5, "Pre/post retention threshold exceeded")
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "02.3_trimmed_fastq_inventory.tsv", inventory)
    write_tsv(output / "02.3_qc_comparison.tsv", comparison)
    print("PASS: 8 libraries, 16 raw checksum log entries, 32 FastQC reports, 16 MultiQC rows")
    print("Retained pairs:", sum(r["read_pairs"] for r in inventory))
    print("Retained bases:", sum(r["total_bases"] for r in inventory))


if __name__ == "__main__":
    main()
