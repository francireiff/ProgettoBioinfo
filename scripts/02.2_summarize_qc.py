#!/usr/bin/env python3
"""Summarize exported FastQC ZIPs and reconcile with the MultiQC table.

Usage: python3 02.2_summarize_qc.py 02.2_QC_evidence.zip 02.2_qc_summary.tsv
"""
import csv
import io
import sys
import zipfile
from pathlib import Path
from decimal import Decimal


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_modules(raw):
    modules = {}
    current = None
    for line in raw.splitlines():
        if line == ">>END_MODULE":
            current = None
        elif line.startswith(">>"):
            name, status = line[2:].split("\t")
            current = {"status": status, "rows": [], "headers": []}
            modules[name] = current
        elif current is not None:
            current["headers" if line.startswith("#") else "rows"].append(
                line.lstrip("#").split("\t"))
    return modules


def summarize(archive):
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        require(z.testzip() is None, "Invalid inner ZIP")
        paths = [n for n in z.namelist() if n.endswith("/fastqc_data.txt")]
        require(len(paths) == 1, "Expected a unique fastqc_data.txt")
        raw = z.read(paths[0]).decode()
    m = parse_modules(raw)
    basic = dict(m["Basic Statistics"]["rows"])
    q = m["Per base sequence quality"]["rows"]
    scores = m["Per sequence quality scores"]["rows"]
    tiles = m["Per tile sequence quality"]["rows"]
    n = m["Per base N content"]["rows"]
    dup = m["Sequence Duplication Levels"]["headers"][0]
    adapter = m["Adapter Content"]
    columns = adapter["headers"][0]
    ad = {r[0]: dict(zip(columns[1:], map(float, r[1:]))) for r in adapter["rows"]}
    terminal = adapter["rows"][-1][0]
    over = m["Overrepresented sequences"]["rows"]
    worst = min(tiles, key=lambda x: float(x[2]))
    total_scores = sum(float(r[1]) for r in scores)
    count = int(basic["Total Sequences"])
    require(total_scores == count, "Per-sequence quality count mismatch")
    low = [r for r in tiles if float(r[2]) < -2]
    sample = basic["Filename"].removesuffix(".fastq.gz")
    run, mate = sample.rsplit("_", 1)
    result = {
        "sample": sample, "run": run, "mate": mate, "fastqc_version": raw.splitlines()[0].split("\t")[1],
        "total_sequences": count, "length_bp": basic["Sequence length"], "gc_pct": basic["%GC"],
        "min_binned_mean_q": min(float(r[1]) for r in q),
        "last_bin": q[-1][0], "last_mean_q": float(q[-1][1]),
        "last_median_q": float(q[-1][2]), "last_q25": float(q[-1][3]),
        "last_q10": float(q[-1][5]),
        "modal_read_mean_q": max(scores, key=lambda x: float(x[1]))[0],
        "read_mean_q_lt20_pct": 100 * sum(float(r[1]) for r in scores if int(r[0]) < 20) / total_scores,
        "read_mean_q_lt30_pct": 100 * sum(float(r[1]) for r in scores if int(r[0]) < 30) / total_scores,
        "max_binned_n_pct": max(float(r[1]) for r in n),
        "estimated_duplicate_pct": 100 - float(dup[1]),
        "adapter_last_position": terminal,
        "universal_adapter_100_104_pct": ad["100-104"]["Illumina Universal Adapter"],
        "universal_adapter_125_129_pct": ad["125-129"]["Illumina Universal Adapter"],
        "universal_adapter_last_pct": ad[terminal]["Illumina Universal Adapter"],
        "polyg_last_pct": ad[terminal]["PolyG"], "polya_last_pct": ad[terminal]["PolyA"],
        "tile_cells": len(tiles), "tile_cells_lt_minus2": len(low),
        "tiles_with_lt_minus2": len({r[0] for r in low}),
        "worst_tile": worst[0], "worst_tile_bin": worst[1], "worst_tile_delta_q": float(worst[2]),
        "overrep_entries": len(over),
        "overrep_polyg_pct": sum(float(r[2]) for r in over if set(r[0]) == {"G"}),
        "overrep_no_hit_entries": sum(r[3] == "No Hit" for r in over),
    }
    result.update({k.lower().replace(" ", "_"): v["status"] for k, v in m.items()})
    return result


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    source, output = map(Path, sys.argv[1:])
    with zipfile.ZipFile(source) as z:
        require(z.testzip() is None, "Invalid evidence ZIP")
        paths = sorted(n for n in z.namelist() if n.endswith("_fastqc.zip"))
        require(len(paths) == 16, "Expected sixteen FastQC ZIPs")
        results = [summarize(z.read(n)) for n in paths]
        table = list(csv.DictReader(io.StringIO(z.read("multiqc/multiqc_fastqc.txt").decode()), delimiter="\t"))
    actual = {r["Sample"]: Decimal(r["Total Sequences"]) for r in table}
    expected = {r["sample"]: r["total_sequences"] for r in results}
    require(len(actual) == len(table) == len(expected) == len(results) == 16, "Duplicate or missing samples")
    require(actual == expected, "FastQC/MultiQC count mismatch")
    require(len({r["run"] for r in results}) == 8, "Unexpected number of runs")
    for run in {r["run"] for r in results}:
        pair = [r for r in results if r["run"] == run]
        require({r["mate"] for r in pair} == {"1", "2"} and len({r["total_sequences"] for r in pair}) == 1,
                f"Mate count mismatch: {run}")
    with output.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"PASS: {len(results)} reports, {sum(expected.values()):,} reads; {output}")


if __name__ == "__main__":
    main()
