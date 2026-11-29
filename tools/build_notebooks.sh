#!/usr/bin/env bash
# Build the notebook views of every module, WITH their outputs.
#
# Every module is authored once, as a plain script:
#
#   statsPy/**/*.py   jupytext "percent" format   (`# %%` cells, `# %% [markdown]`)
#   statsR/**/*.R     knitr::spin format          (`#'` markdown, `#+` chunk options)
#
# This tool turns each script into a notebook and then EXECUTES it, so the
# notebook you open already contains every printed table and every figure,
# drawn under the cell that made it. You can read it like a book and re-run
# any cell to experiment.
#
#   Python  ->  statsPy/notebooks/<track>/<module>.ipynb   (outputs embedded)
#   R       ->  statsR/notebooks/<track>/<module>.Rmd      (source)
#               statsR/notebooks/<track>/<module>.nb.html  (R Notebook with
#                                                           outputs; open it in
#                                                           a browser or RStudio)
#
# Figures are ALSO saved as PNG files under results/python/<module>/ and
# results/r/<module>/ at the root of
# the repository, so you can find them outside the notebook too.
#
# Everything runs inside Docker, as your own user, so nothing it writes is
# owned by root. Nothing is installed on the host.
#
# Usage:
#   tools/build_notebooks.sh                    # both languages, executed
#   tools/build_notebooks.sh python             # one language
#   tools/build_notebooks.sh r F4               # one language, modules matching F4
#   tools/build_notebooks.sh all "" --no-execute   # convert only (fast)
#   JOBS=4 tools/build_notebooks.sh r          # four notebooks at a time
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LANG_FILTER="${1:-all}"
MATCH="${2:-}"
EXECUTE=1
for a in "$@"; do [ "$a" = "--no-execute" ] && EXECUTE=0; done
PY_IMAGE="learn-stats-py:1.0"
R_IMAGE="learn-stats-r:1.0"
JOBS="${JOBS:-1}"          # notebooks built at the same time (JOBS=4 bash ...)
export ROOT EXECUTE PY_IMAGE R_IMAGE

keep() { [ -z "$MATCH" ] || [[ "$(basename "$1")" == *"$MATCH"* ]]; }

# Build one notebook. $1 is python or r, $2 the module script.
build_one() {
  local lang="$1" f="$2" rel base sub cmd out rmd render
  local as_me=(--user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp)
  rel="${f#$ROOT/}"; sub="$(basename "$(dirname "$f")")"
  if [ "$lang" = python ]; then
    base="$(basename "${f%.py}")"; out="statsPy/notebooks/$sub/$base.ipynb"
    cmd="jupytext --to ipynb --output '$out' '$rel' >/dev/null"
    [ "$EXECUTE" = 1 ] && cmd="$cmd && jupyter nbconvert --to notebook --execute --inplace \
      --ExecutePreprocessor.timeout=1800 '$out' >/dev/null 2>&1"
    docker run --rm "${as_me[@]}" -v "$ROOT":/work -w /work "$PY_IMAGE" \
      bash -c "$cmd" >/dev/null 2>&1
  else
    base="$(basename "${f%.R}")"; out="statsR/notebooks/$sub/$base.Rmd"
    render=""
    [ "$EXECUTE" = 1 ] && render="rmarkdown::render('$out', output_format = \
      rmarkdown::html_notebook(toc = TRUE, fig_retina = 1), quiet = TRUE, \
      envir = new.env());"
    docker run --rm "${as_me[@]}" -v "$ROOT":/work -w /work "$R_IMAGE" Rscript -e \
      "knitr::spin('$rel', knit = FALSE, format = 'Rmd'); \
       invisible(file.rename(sub('[.]R\$', '.Rmd', '$rel'), '$out')); $render" \
      >/dev/null 2>&1
  fi
  if [ $? -eq 0 ]; then printf '  %-58s -> %s\n' "$rel" "$out"
  else printf '  %-58s    FAILED\n' "$rel"; fi
}
export -f build_one

# List the scripts to build, one "lang path" per line, in course order.
list=""
for lang in python r; do
  [ "$LANG_FILTER" = all ] || [ "$LANG_FILTER" = "$lang" ] || continue
  dir=statsPy; ext=py; [ "$lang" = r ] && { dir=statsR; ext=R; }
  for sub in foundations core bioinformatics case_studies; do
    [ -d "$ROOT/$dir/$sub" ] || continue
    mkdir -p "$ROOT/$dir/notebooks/$sub"
    for f in "$ROOT/$dir/$sub"/*.$ext; do
      [ -e "$f" ] || continue; keep "$f" || continue
      list+="$lang $f"$'\n'
    done
  done
done

echo "Building notebooks$([ $EXECUTE = 1 ] && echo ', executed'), $JOBS at a time"
log="$(mktemp)"
printf '%s' "$list" | xargs -r -P "$JOBS" -L 1 bash -c 'build_one "$0" "$1"' | tee "$log"
built=$(grep -c -- '->' "$log"); failed=$(grep -c 'FAILED' "$log"); rm -f "$log"

echo "------------------------------------------------------------------------"
printf 'notebooks: %d built, %d failed\n' "$built" "$failed"
[ "$failed" -gt 0 ] && exit 1
exit 0
