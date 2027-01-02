#!/usr/bin/env bash
set -euo pipefail

# Run from repository root only after PM-A approval.
# Reuse existing outputs. Establish a new baseline only if none exists.
data="$HOME/bioinfo_data"
src="$data/derived/dea/task_3.4"
logs="$data/logs/task_3.4"
manifest="$logs/SHA256SUMS"

test -f STATUS.md
test -f DECISIONS.md
test -d results

for task in 3.2 3.3; do
    sha256sum -c "$data/logs/task_$task/SHA256SUMS"
done

sources=(
    "$src/volcano.png"
    "$src/volcano.pdf"
    "$src/volcano_data.tsv"
    "$src/top20_deg.tsv"
    "$src/deg_counts.tsv"
    "$logs/volcano.log"
    "$logs/top20.log"
    "$logs/deg_counts.log"
)
targets=(
    "results/03.4_volcano.png"
    "results/03.4_volcano.pdf"
    "results/03.4_volcano_data.tsv"
    "results/03.4_top20_deg.tsv"
    "results/03.4_deg_counts.tsv"
    "results/03.4_volcano.log"
    "results/03.4_top20.log"
    "results/03.4_deg_counts.log"
)

for i in "${!sources[@]}"; do
    test -s "${sources[i]}"
    if [[ -e "${targets[i]}" || -L "${targets[i]}" ]]; then
        cmp -s "${sources[i]}" "${targets[i]}" || {
            printf 'Conflict: %s\n' "${targets[i]}" >&2
            exit 1
        }
    fi
done

# Evidence is checked against the previously reported successful runs.
grep -Fxq 'PASS: original LFC and adjusted p-values used' "$logs/volcano.log"
grep -Fxq 'PASS: all 493 DEG represented' "$logs/volcano.log"
grep -Fxq 'PASS: volcano plot and plotting data saved' "$logs/volcano.log"
grep -Fxq 'PASS: top 20 significant genes exported' "$logs/top20.log"
grep -Fxq 'PASS: prespecified ordering applied' "$logs/top20.log"
grep -Fxq 'PASS: DEG identities and counts reconciled' "$logs/deg_counts.log"

tmp="$(mktemp "$logs/.SHA256SUMS.XXXXXX")"
trap 'rm -f -- "$tmp"' EXIT
sha256sum -- "${sources[@]}" > "$tmp"
# Require a complete matching baseline, never overwrite a previous one.
if [[ -e "$manifest" || -L "$manifest" ]]; then
    sha256sum -c "$manifest"
    diff -u <(LC_ALL=C sort "$manifest") <(LC_ALL=C sort "$tmp")
elif [[ -e results/03.4_source_SHA256SUMS || -L results/03.4_source_SHA256SUMS ]]; then
    printf 'Existing repository manifest without source baseline; inspect manually.\n' >&2
    exit 1
else
    # Atomic, no-overwrite publication on the same filesystem.
    ln -- "$tmp" "$manifest"
    printf 'Created first task-3.4 checksum baseline (not a historical integrity proof).\n'
fi
sha256sum -c "$manifest"
sources+=("$manifest")
targets+=("results/03.4_source_SHA256SUMS")

# Check all conflicts, including the manifest, before copying.
for i in "${!sources[@]}"; do
    if [[ -e "${targets[i]}" || -L "${targets[i]}" ]]; then
        cmp -s "${sources[i]}" "${targets[i]}" || {
            printf 'Conflict: %s\n' "${targets[i]}" >&2
            exit 1
        }
    fi
done
for i in "${!sources[@]}"; do
    if [[ ! -e "${targets[i]}" ]]; then
        cp --no-clobber -- "${sources[i]}" "${targets[i]}"
    fi
    cmp -- "${sources[i]}" "${targets[i]}"
    printf 'PASS: %s\n' "${targets[i]}"
done
sha256sum -c "$manifest"
printf 'PASS: verified repository copies; private RDS objects not copied\n'
