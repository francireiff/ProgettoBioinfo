#!/usr/bin/env bash
set -euo pipefail

data="$HOME/bioinfo_data"
log="$data/logs/task_3.1"
manifest="$log/SHA256SUMS"

# With no argument, verify the existing recorded checksums without replacing them.
# Use --record only when establishing a new baseline for a reproduced run.
if [[ "${1:-}" == "--record" ]]; then
    sha256sum \
      "$data/derived/gene_level/task_2.6/validated/dds_unfitted.rds" \
      "$data/derived/gene_level/task_2.6/validated/tximport.rds" \
      "$data/derived/dea/task_3.1/dds_filtered_unfitted.rds" \
      "$data/derived/dea/task_3.1/prefilter_audit.tsv" \
      "$log/prefilter.log" \
      "$log/statistical_protocol.log" > "$manifest"
elif [[ $# -ne 0 ]]; then
    printf 'Usage: %s [--record]\n' "$0" >&2
    exit 2
fi
sha256sum -c "$manifest"
