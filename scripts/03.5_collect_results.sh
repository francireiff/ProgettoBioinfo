#!/usr/bin/env bash
set -euo pipefail

# Run from repository root to finalize verified task-3.5 outputs.
# No DEA, ranking, GSEA, staging, commit or push is performed.
data="$HOME/bioinfo_data"
src="$data/derived/dea/task_3.5"
logs="$data/logs/task_3.5"
manifest="$logs/SHA256SUMS"
literal="$logs/"'${name}_initial.log'
initial="$logs/export_R_initial.log"

test -f STATUS.md
test -f DECISIONS.md
test -d results

for task in 3.1 3.2 3.3 3.4; do
    sha256sum -c "$data/logs/task_$task/SHA256SUMS"
done

# Check final analytical evidence before any recovery or copy.
grep -Fxq 'PASS: D exported successfully' "$logs/export_D.log"
grep -Fxq 'PASS: directional ranking exported successfully' "$logs/export_R.log"
for line in     'PASS: D identities, ordering and statistics'     'PASS: R identities, ranking and statistics'     'PASS: D is a subset of R'     'PASS: all independent-filtered genes retained'     'PASS: top 20 reconciled with task 3.4'     'PASS: independent D and R validation completed'; do
    grep -Fxq "$line" "$logs/validation.log"
done
grep -Eq '^Repeated scores after TSV export: 301[[:blank:]]*$' "$logs/validation.log"
grep -Eq '^Repeated scores beyond first occurrence: 301[[:blank:]]*$' "$logs/validation.log"

# Recover the first export log preserved using a literal filename.
# Do not invent a first-validation log: only the terminal transcript exists.
if [[ -e "$literal" || -L "$literal" ]]; then
    if [[ -e "$initial" || -L "$initial" ]]; then
        printf 'Ambiguous initial export log: both names exist; inspect manually.\n' >&2
        exit 1
    fi
    test -f "$literal"
    test ! -L "$literal"
    grep -Fxq '=== R ELIGIBILITY ===' "$literal"
    grep -Fxq 'PASS: directional ranking exported successfully' "$literal"
    if grep -Fq '=== TIE AUDIT ===' "$literal"; then
        printf 'Unexpected initial log contents; inspect manually.\n' >&2
        exit 1
    fi
    # A same-filesystem hard link prevents overwriting an existing destination.
    ln -- "$literal" "$initial"
    cmp -- "$literal" "$initial"
    rm -- "$literal"
    printf 'PASS: initial R export log recovered under canonical name\n'
fi
test -s "$initial"
grep -Fxq '=== R ELIGIBILITY ===' "$initial"
grep -Fxq 'PASS: directional ranking exported successfully' "$initial"

sources=(
    "$src/D.tsv" "$src/D_gene_ids.txt" "$src/R.tsv" "$src/R_scores.tsv"
    "$logs/export_D.log" "$logs/export_R.log" "$logs/validation.log" "$initial"
)
targets=(
    "results/03.5_D.tsv" "results/03.5_D_gene_ids.txt"
    "results/03.5_R.tsv" "results/03.5_R_scores.tsv"
    "results/03.5_export_D.log" "results/03.5_export_R.log"
    "results/03.5_validation.log" "results/03.5_export_R_initial.log"
)

check_conflicts() {
    for i in "${!sources[@]}"; do
        test -s "${sources[i]}"
        if [[ -e "${targets[i]}" || -L "${targets[i]}" ]]; then
            cmp -s "${sources[i]}" "${targets[i]}" || {
                printf 'Conflict: %s\n' "${targets[i]}" >&2
                exit 1
            }
        fi
    done
}
check_conflicts

tmp="$(mktemp "$logs/.SHA256SUMS.XXXXXX")"
trap 'rm -f -- "$tmp"' EXIT
sha256sum -- "${sources[@]}" > "$tmp"
if [[ -e "$manifest" || -L "$manifest" ]]; then
    sha256sum -c "$manifest"
    diff -u <(LC_ALL=C sort "$manifest") <(LC_ALL=C sort "$tmp")
elif [[ -e results/03.5_source_SHA256SUMS || -L results/03.5_source_SHA256SUMS ]]; then
    printf 'Existing repository manifest without source baseline; inspect manually.\n' >&2
    exit 1
else
    ln -- "$tmp" "$manifest"
    printf 'Created first task-3.5 checksum baseline (not a historical integrity proof).\n'
fi

sha256sum -c "$manifest"
sources+=("$manifest")
targets+=("results/03.5_source_SHA256SUMS")
check_conflicts

for i in "${!sources[@]}"; do
    if [[ ! -e "${targets[i]}" && ! -L "${targets[i]}" ]]; then
        cp --update=none -- "${sources[i]}" "${targets[i]}"
    fi
    cmp -- "${sources[i]}" "${targets[i]}"
    printf 'PASS: %s\n' "${targets[i]}"
done
sha256sum -c "$manifest"
printf 'PASS: task-3.5 repository copies verified; private RDS objects not copied\n'
