import csv
import gzip
import re
from pathlib import Path

DATA = Path.home() / "bioinfo_data"
LIMIT = 250_000

with open("config/02.1_fastq_inventory.tsv") as f:
    inventory = list(csv.DictReader(f, delimiter="\t"))

print("Sample\tMate\tReads\tStart_G10\tEnd_G10\t"
      "End_G20\tEnd_G50\tInternal_G10\tAll_G\t"
      "Tail_mean_Q\tUpstream_mean_Q", flush=True)

for row in inventory:
    for mate in ("R1", "R2"):
        path = DATA / row[f"{mate}_path"]

        n = start10 = end10 = end20 = end50 = 0
        internal10 = all_g = 0
        tail_quality = upstream_quality = comparisons = 0

        with gzip.open(path, "rb") as f:
            for _ in range(LIMIT):
                header = f.readline()

                if not header:
                    break

                seq = f.readline().rstrip(b"\r\n")
                f.readline()
                qual = f.readline().rstrip(b"\r\n")

                if not seq or len(seq) != len(qual):
                    raise ValueError(f"Invalid FASTQ record: {path}")

                n += 1

                start = len(seq) - len(seq.lstrip(b"G"))
                end = len(seq) - len(seq.rstrip(b"G"))

                start10 += start >= 10
                end10 += end >= 10
                end20 += end >= 20
                end50 += end >= 50
                all_g += end == len(seq)

                if end < len(seq):
                    core = seq[start:len(seq)-end]
                    internal10 += bool(re.search(rb"G{10,}", core))

                if end >= 10 and len(seq) - end >= 10:
                    tail = qual[-end:]
                    upstream = qual[-end-10:-end]

                    tail_quality += sum(tail) / len(tail) - 33
                    upstream_quality += sum(upstream) / 10 - 33
                    comparisons += 1

        def pct(count):
            return f"{100 * count / n:.4f}"

        print(
            row["sra_run"], mate, n,
            pct(start10), pct(end10), pct(end20),
            pct(end50), pct(internal10), pct(all_g),
            f"{tail_quality / comparisons:.2f}" if comparisons else "NA",
            f"{upstream_quality / comparisons:.2f}" if comparisons else "NA",
            sep="\t", flush=True
        )
