#!/usr/bin/env bash
# Task 1.4 only. Run from an interactive WSL terminal.
set -uo pipefail
umask 077
cd -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1
command -v micromamba >/dev/null || { echo "micromamba not found"; exit 1; }
logroot="$HOME/bioinfo_data/logs"
mkdir -p "$logroot" || exit 1
logdir=$(mktemp -d "$logroot/task_1.4_checks.XXXXXXXX") || exit 1
printf 'Private log directory: %s\n' "$logdir"
printf 'UTC: '; date -u '+%Y-%m-%dT%H:%M:%SZ'
printf 'Kernel: '; uname -srm
printf 'OS: '; grep '^PRETTY_NAME=' /etc/os-release
printf 'Data filesystem:\n'; df -h "$HOME/bioinfo_data"
printf 'Memory:\n'; free -h
printf '\n=== DisGeNET trial (two requests; hidden key) ===\n'
micromamba run -n bioinfo-network python 01.4_probe_disgenet_trial.py 2>&1 | tee "$logdir/disgenet_trial_summary.txt"
auth_status=${PIPESTATUS[*]}
printf '\n=== Existing public-source feasibility probe ===\n'
micromamba run -n bioinfo-network python 01.4_probe_public_sources.py 2>&1 | tee "$logdir/public_sources.txt"
public_status=${PIPESTATUS[*]}
printf '\n=== Locked R / GO / GSEA environment ===\n'
micromamba run -n bioinfo-stats Rscript --vanilla 01.4_check_gsea_environment.R 2>&1 | tee "$logdir/gsea_environment.txt"
r_status=${PIPESTATUS[*]}
printf '\nPipeline statuses (command then tee):\nDisGeNET: %s\nPublic: %s\nR: %s\n' "$auth_status" "$public_status" "$r_status"
printf 'Review outputs: %s\n' "$logdir"
printf 'No Phase 2 downloads, study modules, study-specific mapping, GSEA or distances.\n'
printf 'HTTP status and exit codes do not establish completeness. Review application warnings.\n'
[[ "$auth_status" == "0 0" && "$public_status" == "0 0" && "$r_status" == "0 0" ]]
