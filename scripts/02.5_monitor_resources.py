import argparse
import csv
import shutil
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("pid", type=int)
parser.add_argument("output", type=Path)
parser.add_argument("--interval", type=float, default=30)
args = parser.parse_args()


def process_tree(root):
    output = subprocess.check_output(
        ["ps", "-eo", "pid=,ppid=,rss=,stat=,comm="],
        text=True
    )

    processes = {}

    for line in output.splitlines():
        pid, ppid, rss, stat, comm = line.split(maxsplit=4)

        processes[int(pid)] = {
            "parent": int(ppid),
            "rss": int(rss),
            "stat": stat,
            "comm": comm
        }

    if root not in processes or processes[root]["stat"].startswith("Z"):
        return []

    selected = {root}

    while True:
        expanded = selected | {
            pid for pid, proc in processes.items()
            if proc["parent"] in selected
        }

        if expanded == selected:
            break

        selected = expanded

    return [processes[pid] for pid in selected]


with args.output.open("w") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")

    writer.writerow([
        "UTC", "Processes", "ProcessTree_RSS_KiB",
        "Salmon_RSS_KiB", "MemAvailable_KiB",
        "SwapUsed_KiB", "WSL_Free_Bytes",
        "Windows_Free_Bytes", "SwapIn_Pages", "SwapOut_Pages"
    ])

    samples = 0

    while True:
        processes = process_tree(args.pid)

        if not processes:
            break

        memory = {
            line.split()[0].rstrip(":"): int(line.split()[1])
            for line in Path("/proc/meminfo").read_text().splitlines()
        }

        vmstat = dict(
            line.split()
            for line in Path("/proc/vmstat").read_text().splitlines()
        )

        writer.writerow([
            datetime.now(timezone.utc).isoformat(),
            len(processes),
            sum(p["rss"] for p in processes),
            sum(p["rss"] for p in processes if p["comm"] == "salmon"),
            memory["MemAvailable"],
            memory["SwapTotal"] - memory["SwapFree"],
            shutil.disk_usage(Path.home()).free,
            shutil.disk_usage("/mnt/c").free,
            vmstat["pswpin"],
            vmstat["pswpout"]
        ])

        f.flush()
        samples += 1
        time.sleep(args.interval)

print("Resource measurements:", samples)

if samples == 0:
    raise SystemExit("ERROR: No resource measurements collected")
