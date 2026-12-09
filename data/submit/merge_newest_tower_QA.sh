#!/bin/bash
# merge_newest.sh -- hadd the outputs of the newest job in submit/<date>/<job>/production
# into ../Tower_QA/merged_<date>_<job>.root (Tower_QA sits next to submit/).
#   ./merge_newest.sh            newest job (by modification time)
#   ./merge_newest.sh 2026-11-29/job_test_list    a specific job
# Needs ROOT's hadd in the environment (e.g. after starver SL20c).

set -euo pipefail

SUBMIT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="$SUBMIT_DIR/../Tower_QA"

if [ $# -ge 1 ]; then
  JOB_DIR="$SUBMIT_DIR/$1"
else
  # newest job folder = newest submit/<date>/<job> that has a production/ folder
  JOB_DIR="$(ls -td "$SUBMIT_DIR"/*/*/production 2>/dev/null | head -n 1 | xargs -r dirname)"
fi
if [ -z "$JOB_DIR" ] || [ ! -d "$JOB_DIR/production" ]; then
  echo "No job with a production/ folder found under $SUBMIT_DIR" >&2
  exit 1
fi

JOB_NAME="$(basename "$JOB_DIR")"
DATE_NAME="$(basename "$(dirname "$JOB_DIR")")"
OUT_FILE="$OUT_DIR/Swapped_towers_QA.root"

# non-empty .root outputs (an empty file = job that crashed before writing)
mapfile -t FILES < <(find "$JOB_DIR/production" -maxdepth 1 -name '*.root' -size +0 | sort)
NEMPTY=$(find "$JOB_DIR/production" -maxdepth 1 -name '*.root' -size 0 | wc -l)
NJOBS=$(find "$JOB_DIR/csh" -maxdepth 1 -name '*.csh' 2>/dev/null | wc -l)

echo "Job:     $DATE_NAME/$JOB_NAME"
echo "Outputs: ${#FILES[@]} .root files (empty: $NEMPTY), jobs submitted: $NJOBS"
if [ "${#FILES[@]}" -eq 0 ]; then
  echo "Nothing to merge." >&2
  exit 1
fi
if [ "$NJOBS" -gt 0 ] && [ "${#FILES[@]}" -lt "$NJOBS" ]; then
  echo "WARNING: fewer outputs than jobs - some jobs are still running or failed (check $JOB_DIR/log)."
  read -r -p "Merge anyway? [y/N] " ans
  [[ "$ans" == [yY]* ]] || exit 1
fi

mkdir -p "$OUT_DIR"
hadd -f "$OUT_FILE" "${FILES[@]}"
echo "Wrote $(cd "$OUT_DIR" && pwd)/$(basename "$OUT_FILE")"