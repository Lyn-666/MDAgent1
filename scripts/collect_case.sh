#!/usr/bin/env bash
# Copy a finished run, trajectories included, into the results folder of a case study.
#
#   bash scripts/collect_case.sh runs/<run-name> case_studies/<protein-folder>
#
# The run is copied to case_studies/<protein-folder>/results/<run-name>/, with its log
# (runs/<run-name>.log) when there is one. Symbolic links are followed, so runs saved
# elsewhere with "save the results to ..." are copied too. Git does not commit the
# trajectories and checkpoints (see .gitignore): they stay on this computer.
set -euo pipefail

run=${1:?"Give the run folder, for example runs/1yrf-stability"}
dest=${2:?"Give the case-study folder, for example case_studies/villin-headpiece-HP35-1YRF"}
run=${run%/}
dest=${dest%/}

if [ ! -d "$run" ]; then echo "No run folder $run" >&2; exit 1; fi
if [ ! -d "$dest" ]; then echo "No case-study folder $dest" >&2; exit 1; fi

name=$(basename "$run")
out="$dest/results/$name"
if [ -e "$out" ]; then echo "$out exists already. Remove it first to copy again." >&2; exit 1; fi

echo "Size of the run: $(du -shL "$run" | cut -f1). Free space here: $(df -h "$dest" | awk 'NR==2 {print $4}')"
mkdir -p "$out"
cp -RL "$run"/. "$out"/
if [ -f "$run.log" ]; then cp "$run.log" "$out/"; fi
echo "Copied to $out ($(du -sh "$out" | cut -f1))."
