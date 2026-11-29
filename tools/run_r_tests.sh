#!/usr/bin/env bash
# =============================================================================
# Run every R module in Docker and report pass/fail.
#   bash tools/run_r_tests.sh            # all modules
#   bash tools/run_r_tests.sh core       # only statsR/core
#   bash tools/run_r_tests.sh bioinformatics
#   bash tools/run_r_tests.sh foundations
#   bash tools/run_r_tests.sh case_studies
# =============================================================================
set -uo pipefail
IMAGE="${IMAGE:-learn-stats-r:1.0}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FILTER="${1:-}"
cd "$ROOT"

mapfile -t FILES < <(find statsR \( -name '[0-9]*.R' -o -name 'C[0-9]*.R' -o -name 'F[0-9]*.R' \) | grep -v -e '/notebooks/' -e '/.ipynb_checkpoints/' \
                     | grep -v '/renv/' | sort)
if [[ -n "$FILTER" ]]; then
  mapfile -t FILES < <(printf '%s\n' "${FILES[@]}" | grep "/$FILTER/")
fi

pass=0; fail=0; failed=()
printf '%-62s %-8s %8s\n' "MODULE" "STATUS" "SECONDS"
printf '%s\n' "--------------------------------------------------------------------------------"
for f in "${FILES[@]}"; do
  start=$(date +%s)
  if docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e STATS_OUT=/tmp/stats-out -v "$ROOT":/work -w /work \
       "$IMAGE" Rscript "$f" > "/tmp/$(basename "$f").log" 2>&1; then
    status="PASS"; pass=$((pass+1))
  else
    status="FAIL"; fail=$((fail+1)); failed+=("$f")
  fi
  printf '%-62s %-8s %8s\n' "$f" "$status" "$(( $(date +%s) - start ))"
done
printf '%s\n' "--------------------------------------------------------------------------------"
echo "PASS: $pass   FAIL: $fail"
if (( fail )); then
  echo "Failed modules:"; printf '  %s\n' "${failed[@]}"
  echo "Logs are in /tmp/<module>.log"
  exit 1
fi
