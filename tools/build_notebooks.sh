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
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LANG_FILTER="${1:-all}"
MATCH="${2:-}"
EXECUTE=1
for a in "$@"; do [ "$a" = "--no-execute" ] && EXECUTE=0; done
PY_IMAGE="learn-stats-py:1.0"
R_IMAGE="learn-stats-r:1.0"
AS_ME=(--user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp)
built=0; failed=0

keep() { [ -z "$MATCH" ] || [[ "$(basename "$1")" == *"$MATCH"* ]]; }

if [ "$LANG_FILTER" = all ] || [ "$LANG_FILTER" = python ]; then
  echo "Python: .py -> .ipynb$([ $EXECUTE = 1 ] && echo ' (executed)')"
  for sub in foundations core bioinformatics case_studies; do
    [ -d "$ROOT/statsPy/$sub" ] || continue
    mkdir -p "$ROOT/statsPy/notebooks/$sub"
    for f in "$ROOT/statsPy/$sub"/*.py; do
      [ -e "$f" ] || continue; keep "$f" || continue
      rel="${f#$ROOT/}"; base="$(basename "${f%.py}")"
      out="statsPy/notebooks/$sub/$base.ipynb"
      cmd="jupytext --to ipynb --output '$out' '$rel' >/dev/null"
      [ $EXECUTE = 1 ] && cmd="$cmd && jupyter nbconvert --to notebook --execute --inplace \
        --ExecutePreprocessor.timeout=1800 '$out' >/dev/null 2>&1"
      if docker run --rm "${AS_ME[@]}" -v "$ROOT":/work -w /work "$PY_IMAGE" \
           bash -c "$cmd" >/dev/null 2>&1; then
        printf '  %-58s -> %s\n' "$rel" "$out"; built=$((built + 1))
      else
        printf '  %-58s    FAILED\n' "$rel"; failed=$((failed + 1))
      fi
    done
  done
fi

if [ "$LANG_FILTER" = all ] || [ "$LANG_FILTER" = r ]; then
  echo "R: .R -> .Rmd$([ $EXECUTE = 1 ] && echo ' -> .nb.html (executed)')"
  for sub in foundations core bioinformatics case_studies; do
    [ -d "$ROOT/statsR/$sub" ] || continue
    mkdir -p "$ROOT/statsR/notebooks/$sub"
    for f in "$ROOT/statsR/$sub"/*.R; do
      [ -e "$f" ] || continue; keep "$f" || continue
      rel="${f#$ROOT/}"; base="$(basename "${f%.R}")"
      rmd="statsR/notebooks/$sub/$base.Rmd"
      render=""
      [ $EXECUTE = 1 ] && render="rmarkdown::render('$rmd', output_format = \
        rmarkdown::html_notebook(toc = TRUE, fig_retina = 1), quiet = TRUE, \
        envir = new.env());"
      if docker run --rm "${AS_ME[@]}" -v "$ROOT":/work -w /work "$R_IMAGE" Rscript -e \
           "knitr::spin('$rel', knit = FALSE, format = 'Rmd'); \
            invisible(file.rename(sub('[.]R\$', '.Rmd', '$rel'), '$rmd')); $render" \
           >/dev/null 2>&1; then
        printf '  %-58s -> %s\n' "$rel" "$rmd"; built=$((built + 1))
      else
        printf '  %-58s    FAILED\n' "$rel"; failed=$((failed + 1))
      fi
    done
  done
fi

echo "------------------------------------------------------------------------"
printf 'notebooks: %d built, %d failed\n' "$built" "$failed"
[ "$failed" -gt 0 ] && exit 1
exit 0
