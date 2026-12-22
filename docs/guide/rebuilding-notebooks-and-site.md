# Rebuilding the notebooks and the web site

```bash
bash tools/build_notebooks.sh                    # both languages, executed
bash tools/build_notebooks.sh python             # one language
bash tools/build_notebooks.sh r 13_              # modules whose name contains "13_"
bash tools/build_notebooks.sh all "" --no-execute   # convert only (fast)
JOBS=4 bash tools/build_notebooks.sh r            # four notebooks at a time
python3 tools/build_html.py                      # the web site, in html/
bash tools/make_html.sh                          # both steps in one: notebooks, then html/
```

Python notebooks (`.ipynb`) are committed with their results. The R notebook
pages (`.nb.html`) and the `html/` folder are built, not committed, to keep
the repository small; the R `.Rmd` sources are committed.

**The web site.** `tools/build_html.py` writes the whole site into `html/`:
the home page (the list of topics, from `docs/_template.html`), every
notebook in Python and R, the README and every page under `docs/`. On every
push to `main`, the `site` workflow (`.github/workflows/site.yml`) runs the R
notebooks, builds the site the same way and publishes it on GitHub Pages. In
the repository settings, Pages must use "GitHub Actions" as its source.
