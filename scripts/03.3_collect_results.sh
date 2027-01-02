#!/usr/bin/env bash
set -euo pipefail

# Run from the repository root after PM-A approval.
# Copy validated tables and evidence without recomputing DEA or shrinkage.
data="$HOME/bioinfo_data"
src="$data/derived/dea/task_3.3"
logs="$data/logs/task_3.3"

test -f STATUS.md
test -f DECISIONS.md
test -d results

for task in 3.1 3.2 3.3; do
    sha256sum -c "$data/logs/task_$task/SHA256SUMS"
done

sources=(
    "$src/sessionInfo.txt"
    "$src/wald_results_complete.tsv"
    "$src/lfc_comparison.tsv"
    "$logs/fitting.log"
    "$logs/wald_results.log"
    "$logs/shrinkage.log"
    "$logs/validation.log"
    "$logs/validation_failed_attributes.log"
    "$logs/SHA256SUMS"
)
targets=(
    "results/03.3_sessionInfo.txt"
    "results/03.3_wald_results_complete.tsv"
    "results/03.3_lfc_comparison.tsv"
    "results/03.3_fitting.log"
    "results/03.3_wald_results.log"
    "results/03.3_shrinkage.log"
    "results/03.3_validation.log"
    "results/03.3_validation_failed_attributes.log"
    "results/03.3_source_SHA256SUMS"
)

# Check all conflicts before copying. Existing identical files are accepted.
for i in "${!sources[@]}"; do
    test -f "${sources[i]}"
    if [[ -e "${targets[i]}" || -L "${targets[i]}" ]]; then
        cmp -s "${sources[i]}" "${targets[i]}" || {
            printf 'Conflict: %s\n' "${targets[i]}" >&2
            exit 1
        }
    fi
done

for i in "${!sources[@]}"; do
    if [[ ! -e "${targets[i]}" ]]; then
        cp -- "${sources[i]}" "${targets[i]}"
    fi
    cmp -- "${sources[i]}" "${targets[i]}"
    printf 'PASS: %s\n' "${targets[i]}"
done

printf 'PASS: verified repository copies; private RDS objects not copied\n'
