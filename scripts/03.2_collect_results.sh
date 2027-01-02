#!/usr/bin/env bash
set -euo pipefail

# Run from the repository root, after PM-A approval.
# Reuse original validated outputs without rerunning the analysis.
data="$HOME/bioinfo_data"
src="$data/derived/dea/task_3.2"
logs="$data/logs/task_3.2"

test -f STATUS.md
test -f DECISIONS.md
test -d results

sha256sum -c "$data/logs/task_3.1/SHA256SUMS"
sha256sum -c "$logs/SHA256SUMS"

sources=(
    "$src/pca.png"
    "$src/pca.pdf"
    "$src/pca_scores.tsv"
    "$src/pca_selected_genes.tsv"
    "$logs/vst.log"
    "$logs/pca.log"
    "$logs/SHA256SUMS"
)
targets=(
    "results/03.2_pca.png"
    "results/03.2_pca.pdf"
    "results/03.2_pca_scores.tsv"
    "results/03.2_pca_selected_genes.tsv"
    "results/03.2_vst.log"
    "results/03.2_pca.log"
    "results/03.2_source_SHA256SUMS"
)

# Complete conflict checks before any copy.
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

printf 'PASS: verified repository copies; private VST RDS not copied\n'
