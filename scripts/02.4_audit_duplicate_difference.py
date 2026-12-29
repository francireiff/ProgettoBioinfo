import csv
import sys
import hashlib
from collections import defaultdict, Counter
from pathlib import Path

work = Path(sys.argv[1])
log = Path.home() / "bioinfo_data/logs/task_2.4/extended"

groups = defaultdict(list)

with (log / "identical_sequence_groups.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        groups[row["group"]].append(row["transcript_id"])

membership = {
    tx: group
    for group, members in groups.items()
    for tx in members
}

observed = Counter()

with (work / "index/duplicate_clusters.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        a = membership[row["RetainedRef"]]
        b = membership[row["DuplicateRef"]]

        assert a == b
        observed[a] += 1

suspects = set()

for group, members in groups.items():
    expected = len(members) - 1

    if observed[group] != expected:
        print("Group:", group)
        print("Expected duplicate pairs:", expected)
        print("Observed duplicate pairs:", observed[group])
        print("Members:", members)
        suspects.update(members)

print("=== CLEANED SEQUENCES ===")

current = None
sequence = []

with (work / "tmp/cleaned_refs.fa").open() as f:
    for line in f:
        if line.startswith(">"):
            if current in suspects:
                seq = "".join(sequence)
                print(current, len(seq),
                      hashlib.sha256(seq.encode()).hexdigest())

            current = line[1:].split()[0]
            sequence = []

        elif current in suspects:
            sequence.append(line.strip())

if current in suspects:
    seq = "".join(sequence)
    print(current, len(seq),
          hashlib.sha256(seq.encode()).hexdigest())
