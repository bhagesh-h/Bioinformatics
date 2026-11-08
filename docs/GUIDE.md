# Full guide

The [README](../README.md) gets you from nothing to a running notebook with one
command. This guide has everything else: what every file is, how to run modules
as scripts, the tests, rebuilding the notebooks, the environment, the Claude
skill, and troubleshooting.

## Table of contents

1. [What is in here](#1-what-is-in-here)
2. [Requirements](#2-requirements)
3. [Starting the notebooks](#3-starting-the-notebooks)
4. [Running a module as a script](#4-running-a-module-as-a-script)
5. [Directory structure](#5-directory-structure)
6. [The four kinds of file](#6-the-four-kinds-of-file)
7. [How to learn from this](#7-how-to-learn-from-this)
8. [How to solve the problems](#8-how-to-solve-the-problems)
9. [Module map](#9-module-map)
10. [Running the tests](#10-running-the-tests)
11. [Building the notebooks](#11-building-the-notebooks)
12. [Reproducing the environment](#12-reproducing-the-environment)
13. [Conventions used throughout](#13-conventions-used-throughout)
14. [Using real public data](#14-using-real-public-data)
15. [The course map page](#15-the-course-map-page)
16. [Using it as a Claude skill](#16-using-it-as-a-claude-skill)
17. [Troubleshooting](#17-troubleshooting)
18. [Licence](#18-licence)


## 1. What is in here

| Component | Count | What it is |
|---|---|---|
| [`cheatsheet.md`](../cheatsheet.md) | 1 reference card | Notation, 206 definitions and 392 key equations with their symbols explained, generated from `stats.md` and `glossary.md` by `tools/build_cheatsheet.py` |
| `stats.md` | Part 0 + 46 topics, 409 numbered equations | The mathematical companion. **Part 0 starts from zero and assumes no maths at all**; Topics 1-46 are the full treatment. Every equation is followed by a "where" clause defining each symbol, and key terms link to the glossary |
| [`glossary.md`](../glossary.md) | 206 entries | Plain-language definitions with a formula, a worked example and (for many) a figure: variance, p-value, negative binomial, dispersion, pseudobulk, and the coding terms used in the modules |
| `statsPy/course.py`, `statsR/course.R` | 2 helper files | The small shared toolkit every module loads: `setup`, `show` / `show_plot` (draw a figure inline **and** save it), `show_table`, `show_equations` / `show_animation` (play the animations), and the fill-in-the-blank machinery (`___`, `exercise`, `check`) |
| `statsPy/biostat/`, `statsR/biostat/` | 13 files each | The **course library**: every function the modules build (sampling, plots, tests, models, transforms...), saved from marked notebook cells by `tools/build_library.py` and reused by later modules |
| [`animations/`](../animations/README.md) | 409 equation videos + concept videos | A short video for every numbered equation of `stats.md` (question, equation, a moving picture coloured like its symbols, takeaway), made with [manimgx](https://manimgx.academa.ai) inside the Python image by `tools/build_animations.sh`; the notebooks play them, and they stay in `animations/rendered/` for reuse |
| `statsPy/foundations/`, `statsR/foundations/` | 6 modules each | Statistics from scratch for absolute beginners: variables, probability, distributions, standard errors, p-values, causal roles |
| `statsPy/core/`, `statsR/core/` | 30 modules each | Statistical foundations, from study design to reproducibility, then modern multiple testing, measurement error, meta-analysis, conformal prediction and simulation design |
| `statsPy/bioinformatics/`, `statsR/bioinformatics/` | 17 modules each | Applied analyses: RNA-seq, single-cell, methylation, GWAS, proteomics, microbiome, spatial, survival, enrichment, networks, trajectories, deconvolution, statistical genetics, omics design, longitudinal causal inference, interpretability |
| `statsPy/exercises/`, `statsR/exercises/` | 4 exercises each | Integrative problem sets combining several topics, with full worked solutions |
| `statsPy/notebooks/`, `statsR/notebooks/` | 57 each | **Executed** notebooks generated from every script: `.ipynb` with all tables and figures embedded; `.Rmd` plus a rendered R Notebook (`.nb.html`) |
| `statsPy/html/`, `statsR/html/` | 57 pages each + index | The executed notebooks as plain web pages, made by `tools/build_html.py`; open `index.html` in any browser |
| `tools/` | 21 scripts | Test runners, solution checker, notebook, web-page and library builders, animation tools, site and logo builders, cross-reference generator, cheatsheet and figure builders, glossary linker, skill builder, fast doc checks, public-dataset fetcher (`fetch_data.py`, see [`data/README.md`](../data/README.md)) |
| `docs/` | 1 page + figures | A single-page map of all 57 modules and their dependencies, for GitHub Pages; `docs/figures/` holds the 96 figures used in `stats.md` and `glossary.md` (built by `tools/build_figures.py`) |
| `env/`, `docker/` | - | Pinned environment manifests and Dockerfiles |

The R and Python tracks are **parallel but not identical**. They cover the same
statistics, and where the two languages differ in an instructive way the
modules say so - for example `nlme::lme` reports denominator degrees of
freedom that `statsmodels.mixedlm` does not, which changes the answer when
there are few clusters (`E1`).


## 2. Requirements

* **Docker.** That is the entire list.
* About 3 GB of disk for the two images (Python 1.2 GB, R 1.8 GB).
* A terminal. Everything below is run from the repository root.

You do **not** need R, Python, conda, or any package installed locally. If you
already have them, this material does not touch them.


## 3. Starting the notebooks

One command opens the executed notebooks in your browser:

```bash
bash start.sh          # Python notebooks, in JupyterLab
bash start.sh r        # R notebooks, in RStudio
bash start.sh stop     # stop them (Ctrl+C in the start window does the same)
```

What `start.sh` does, so nothing about it is a surprise:

1. Checks that Docker is installed and running, and says what to do if not.
2. Builds the image the first time it is needed: `learn-stats-py:1.0`
   (about 10 minutes), or `learn-stats-r:1.0` plus the thin RStudio layer
   `learn-stats-rstudio:1.0` from `docker/Dockerfile.rstudio` (about 25
   minutes together). Later runs start in a few seconds.
3. Starts the server with this folder mounted, so notebooks you change and
   figures you make are saved here. JupyterLab runs as your own user id;
   RStudio maps its `rstudio` user to your id on Linux, and Docker Desktop
   does the same on macOS and Windows.
4. Picks the first free port from 8888 (Jupyter) or 8787 (RStudio), waits
   until the server answers, and opens your browser: JupyterLab on the first
   foundations notebook, RStudio in `statsR/notebooks/`.
5. Stays attached. Ctrl+C, or closing the window, stops the container.

**Security.** Both servers listen on `127.0.0.1` only, so they cannot be
reached from another computer. JupyterLab also needs the random token in the
address that `start.sh` prints. RStudio runs without a password
(`DISABLE_AUTH=true`), which is safe only because of the `127.0.0.1` binding;
do not change that binding to `0.0.0.0`.

**Options.** `NO_BROWSER=1 bash start.sh` prints the address without opening a
browser (useful over SSH: forward the port with `ssh -L 8888:127.0.0.1:8888`).

**Windows.** Docker Desktop on Windows runs on WSL 2. Open the Ubuntu (WSL)
terminal, go to the course folder, and run `bash start.sh` there.

**By hand.** The same thing without the script:

```bash
# JupyterLab at http://127.0.0.1:8888 (the log prints the address with its token)
docker run --rm -p 127.0.0.1:8888:8888 --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e MPLCONFIGDIR=/tmp -v "$PWD":/work -w /work \
    learn-stats-py:1.0 jupyter lab --ip=0.0.0.0 --no-browser

# RStudio at http://127.0.0.1:8787
docker build -t learn-stats-rstudio:1.0 -f docker/Dockerfile.rstudio docker/
docker run --rm -p 127.0.0.1:8787:8787 -e DISABLE_AUTH=true \
    -e USERID="$(id -u)" -e GROUPID="$(id -g)" \
    -v "$PWD":/home/rstudio/learn learn-stats-rstudio:1.0
```

Reading only needs a browser: every `.ipynb` renders on GitHub, and every
`statsR/notebooks/**/*.nb.html` opens directly in a browser with all code,
tables and figures.


## 4. Running a module as a script

The notebooks are the easiest way in, but every module is also a plain
script that runs top to bottom and prints a narrated analysis. The images are
built by `start.sh` the first time; to build them by hand (once, about 10
minutes each):

```bash
docker build -t learn-stats-py:1.0 -f docker/Dockerfile.python .
docker build -t learn-stats-r:1.0  -f docker/Dockerfile.r      .
```

Then run a module:

```bash
#    New to statistics? Start with the foundations track:
docker run --rm -v "$PWD":/work -w /work learn-stats-py:1.0 \
    python statsPy/foundations/F1_variables_populations_samples.py

#    Already comfortable with standard errors and p-values? Start at Topic 1:
docker run --rm -v "$PWD":/work -w /work learn-stats-py:1.0 \
    python statsPy/core/01_study_design_and_estimands.py

# Or the R version of either
docker run --rm -v "$PWD":/work -w /work learn-stats-r:1.0 \
    Rscript statsR/foundations/F1_variables_populations_samples.R
```

Each module prints a narrated analysis to the terminal and writes any figures
under `results/<module_name>/`. To put figures somewhere else, set `STATS_OUT`:

```bash
docker run --rm -e STATS_OUT=/work/myresults -v "$PWD":/work -w /work \
    learn-stats-py:1.0 python statsPy/core/17_pca.py
```

A convenience wrapper, so you do not have to type the `docker run` line each
time:

```bash
# put this in your shell profile if you like
runpy() { docker run --rm -v "$PWD":/work -w /work learn-stats-py:1.0 python "$@"; }
runr()  { docker run --rm -v "$PWD":/work -w /work learn-stats-r:1.0 Rscript "$@"; }

runpy statsPy/core/08_multiple_testing.py
runr  statsR/core/08_multiple_testing.R
```


## 5. Directory structure

```
.
+-- README.md                      <- start here: one command to the notebooks
+-- start.sh                       <- that command (bash start.sh, or bash start.sh r)
+-- stats.md                       <- the mathematical companion (read alongside)
+-- glossary.md                    <- every term defined, with formula and example
+-- cheatsheet.md                  <- generated reference card
+-- CURRICULUM.md                  <- the decision-centred syllabus this grew from
|
+-- skills/bioinformatics-statistics/  <- the course as an importable Claude skill (generated, see §16)
+-- dist/bioinformatics-statistics.skill  <- the same, zipped for upload
+-- skill_src/                     <- hand-written skill sources: SKILL.md, tested toolkit
|
+-- statsPy/                       -- PYTHON TRACK --------------------------
|   +-- foundations/               6 beginner modules       (F1 ... F6)
|   +-- core/                      30 statistics modules    (00-19, 28a, 31-40)
|   +-- bioinformatics/            17 applied modules       (20-30, 41-46)
|   +-- exercises/                 4 integrative problem sets (E1 ... E4)
|   +-- course.py                  shared helpers: setup, show, show_equations, ___, exercise, check
|   +-- biostat/                   the course library, built from the modules (tools/build_library.py)
|   +-- notebooks/                 generated, EXECUTED .ipynb, mirroring the above
|   |   +-- foundations/  core/  bioinformatics/  exercises/
|   \-- html/                      the notebooks as web pages, with index.html
|
+-- statsR/                        -- R TRACK -------------------------------
|   +-- foundations/               6 beginner modules       (F1 ... F6)
|   +-- core/                      30 statistics modules    (00-19, 28a, 31-40)
|   +-- bioinformatics/            17 applied modules       (20-30, 41-46)
|   +-- exercises/                 4 integrative problem sets (E1 ... E4)
|   +-- course.R                   shared helpers in `course`: setup, show_plot, show_equations, library; .___, exercise
|   +-- biostat/                   the course library, built from the modules (tools/build_library.py)
|   +-- notebooks/                 generated .Rmd + rendered .nb.html, mirroring the above
|   |   +-- foundations/  core/  bioinformatics/  exercises/
|   \-- html/                      the notebooks as web pages, with index.html
|
+-- animations/
|   +-- README.md                  index of every video (tools/list_animations.py)
|   +-- scenes/                    manimgx scene code: equations.py, visuals*.py, visual_specs.py
|   +-- equations/equations.json   the numbered equations of stats.md (tools/extract_equations.py)
|   \-- rendered/                  the videos: <concept>.mp4 and equations/eq_<number>.mp4
|
+-- env/
|   +-- requirements.txt           Python dependencies, pinned by lower bound
|   +-- r-packages.R               R dependencies - documentation AND installer
|   +-- environment.yml            conda environment for both tracks
|   \-- VERSIONS.md                exact versions last tested
|
+-- docker/
|   +-- Dockerfile.python          python:3.13-slim + env/requirements.txt (+ JupyterLab, manimgx)
|   +-- Dockerfile.r               rocker/r-ver:4.5.2 (pinned CRAN snapshot)
|   +-- Dockerfile.rstudio         the R image plus RStudio Server, for start.sh r
|   \-- rstudio-prefs.json         RStudio defaults (start in statsR/notebooks/)
|
+-- tools/
|   +-- run_python_tests.sh        run every Python module, report PASS/FAIL
|   +-- run_r_tests.sh             run every R module, report PASS/FAIL
|   +-- check_solutions.sh         run every module with its SOLUTIONS enabled
|   +-- uncomment_solutions.py     helper used by check_solutions.sh
|   +-- build_notebooks.sh         regenerate all notebooks from the scripts
|   +-- build_html.py              the executed notebooks as web pages (statsPy/html, statsR/html)
|   +-- build_library.py           save the marked notebook cells as the course library (biostat/)
|   +-- check_library.R            check that R library code names every package (stats::sd)
|   +-- build_animations.sh        render the animations with manimgx, inside the Python image
|   +-- extract_equations.py       collect the numbered equations of stats.md for the animations
|   +-- insert_animations.py       put each module's equation videos at the end of its sections
|   +-- list_animations.py         write animations/README.md, the index of the videos
|   +-- build_site.py              regenerate docs/index.html from the headers
|   +-- build_logo.py              make the photocopied web logo and favicon
|   +-- build_crossref.py          regenerate the module tables in stats.md
|   +-- build_cheatsheet.py        regenerate cheatsheet.md
|   +-- build_figures.py           regenerate docs/figures/ (with an overlap check)
|   +-- link_glossary.py           link glossary terms in stats.md
|   +-- build_skill.py             regenerate the Claude skill and dist/*.skill
|   +-- fetch_data.py              optional: fetch the real public datasets
|   \-- check_docs.py              fast consistency checks, no Docker needed
|
+-- docs/
|   +-- GUIDE.md                   <- this guide
|   +-- index.html                 the module map (GitHub Pages entry point)
|   +-- _template.html             its source, with the data injected
|   +-- logo/                      the logo, its photocopied web copy and favicon
|   \-- figures/                   figures for stats.md and glossary.md
|
+-- data/
|   +-- README.md                  where to get the REAL public dataset for
|   |                              each applied module (see §14)
|   +-- raw/                       (empty - all data is simulated in-module)
|   \-- derived/
\-- results/                       figures saved on every run: results/python/<module>/, results/r/<module>/
```

### Naming

| Pattern | Meaning |
|---|---|
| `F1`-`F6` | foundations - statistics from zero, no prerequisites |
| a number | **the `stats.md` topic number**, whether the module lives in `core/` or `bioinformatics/` |
| `28a` / `28b` | Topic 28 needs two modules: `28a` core machinery, `28b` applied |
| `34` | the one module covering two topics, 34 and 35 |
| `00` | setup and house rules; no topic of its own |
| `E1`-`E4` | integrative exercises that combine several modules |

**A module's number is its topic number.** Topic 24 is
`bioinformatics/24_gwas_association`; Topic 36 is
`core/36_modern_multiple_testing`. You never need a lookup table to go from
the document to the code, or back.

The cost of that choice is that **the number is not the reading order**. The
applied modules are numbered 20-30 because that is where their topics sit, but
they are read after the core track. The order is in
[§7](#7-how-to-learn-from-this).


## 6. The four kinds of file

**1. `stats.md` - the mathematics.** Part 0 (statistics from zero, no maths
assumed) plus 46 topics, 404 numbered equations in total (each followed by a
definition of every symbol in it), 54 topic figures, a
notation table, three appendices (a distribution reference sheet, the
identities worth memorising, and a symbol-to-code dictionary showing the same
quantity in R and Python). Every script cross-references it by equation
number, e.g. `eq. (1.8)`. Read a topic, then run the matching module.

**2. The scripts - `.py` and `.R`.** These are the source of truth. They are
plain scripts: no notebook JSON, no hidden state, diffable and greppable. They
are what the tests execute. Every module has the same shape:

```
header              title, curriculum link (topic and equation numbers),
                    what the module assumes, a "What you will learn" table
                    pairing each statistical idea with the Python/R skill
setup               loads statsPy/course.py or statsR/course.R
numbered sections   the formula (with every symbol defined), then
                    "What this cell does / Inputs / Output", the code,
                    the figure drawn right under it, and "What you see"
Problems            2-4 fill-in-the-blank problems, each preceded by the
                    plot or table it is about, with the expected result,
                    a commented worked solution and an explanation
what to take away   the module in four to six lines
```

Every figure is shown inline in the notebook **and** saved as a PNG under
`results/python/<module>/` or `results/r/<module>/`.

Across both languages that is **308 problems**, each with a worked solution
and an explanation of why the obvious alternative is wrong.

**3. The notebooks - `.ipynb` and `.Rmd`.** Generated from the scripts by
`tools/build_notebooks.sh`; see [§11](#11-building-the-notebooks). They are a
*view*, never the source. **Do not edit a notebook**: your changes will be
overwritten the next time they are built. Edit the script and rebuild.

**4. The tools.** Shell scripts that run everything in Docker. See
[§10](#10-running-the-tests).


## 7. How to learn from this

### Start here if you have never studied statistics

You are the intended reader of the **foundations track**, and nothing in it
assumes any mathematics beyond arithmetic.

1. Read **Part 0 of `stats.md`**: it defines every term from scratch and ends
   with a plain-English glossary.
2. Run **`F1` -> `F6`** in your language of choice. Each one *simulates* an
   entire population so you can see the true answer, then shows what happens
   when you only get a sample of it.
3. Then join the main path below at Topic 1.

| Module | What it gives you |
|---|---|
| `F1` | units, populations, samples; why bias and noise are different problems |
| `F2` | probability, independence, and why $P(A\mid B) \neq P(B\mid A)$ |
| `F3` | the distributions, and the mechanism behind each one |
| `F4` | estimates, standard errors, SD vs SE, the central limit theorem |
| `F5` | confidence intervals and every kind of p-value |
| `F6` | the linear model, and confounders vs mediators vs colliders |

The foundations are not a simplified version of the main course. They are the
same ideas, verified by simulation, before the biology is layered on.

### The intended path

1. **Read the topic in `stats.md`.** Get the definitions and the equations.
2. **Run the module** and read its output alongside the script. The narration
   refers to numbers that were just printed; the point is to connect the
   equation to a number you watched appear.
3. **Break it.** Change a parameter - the sample size, the effect, the
   correlation - and re-run. Most modules are built so that one parameter
   controls whether the method works.
4. **Do the PROBLEMS** at the end of the module ([§8](#8-how-to-solve-the-problems)).
5. **After a block of modules, do the matching exercise** (`E1`-`E4`).

### Suggested order

Module numbers follow `stats.md`, so they are deliberately **not** in reading
order. This is:

<!-- BEGIN crossref:reading-order -->
| Stage | Modules, in order | Exercise |
|---|---|---|
| Absolute basics | `F1` `F2` `F3` `F4` `F5` `F6` | - |
| Foundations | `00` `01` `02` `03` `04` `05` `06` `07` `08` `09` | `E1` design audit |
| Models | `10` `11` `12` `13` `14` `15` | - |
| High-dimensional | `16` `17` `18` `19` | - |
| Inference and validation | `28a` `31` `32` `33` `34` | `E3` prediction audit, `E4` causal question |
| Modern core methods | `36` `37` `38` `39` `40` | - |
| Applied assays | `20` `21` `22` `23` `24` `25` `26` `27` `28b` `29` `30` | `E2` RNA-seq end to end |
| Advanced applied | `41` `42` `43` `44` `45` `46` | - |
<!-- END crossref:reading-order -->

If you are here for one assay, read `01`, `08`, `13` and `19` first - those
four cover the mistakes that actually invalidate published analyses - then go
straight to your module in `bioinformatics/`.

### If you are short of time

Run these six, in this order. They contain most of what goes wrong in practice:

`01_study_design_and_estimands`, `08_multiple_testing`,
`19_batch_effects`, `31_prediction_and_validation`,
`32_causal_inference`, `20_bulk_rnaseq_differential_expression`


## 8. How to solve the problems

Every module ends with **fill-in-the-blank problems** - 308 in total across
the two languages. You do not need to know Python or R to start: each problem
is almost complete code with one or two blanks to fill, so the task is the
statistical decision, and the code teaches you the language as you go.

```python
with exercise():
    vif = 1 / (1 - ___)                      # Python: replace ___
    print(f"VIF = {vif:.1f}")
## SOLUTION (uncomment to check)
# vif = 1 / (1 - R2)
# print(f"VIF = {vif:.1f}")
```

```r
exercise({
  vif <- 1 / (1 - .___)                      # R: replace .___
  cat(sprintf("VIF = %.1f\n", vif))
})
## SOLUTION (uncomment to check)
# vif <- 1 / (1 - R2)
# cat(sprintf("VIF = %.1f\n", vif))
```

While a blank is still there, the cell prints *"Not yet: replace every ___ in
this cell"* instead of failing, so the rest of the notebook keeps running.

**The workflow:**

1. Look at the figure or table above the problem and read "Your task" and
   "What you should see".
2. Replace the blank(s) and run the cell; compare with "What you should see".
3. If stuck, uncomment the solution block (select it and press `Ctrl+/` in
   VS Code or Jupyter, `Ctrl+Shift+C` in RStudio) and run it.
4. Read the **Explanation** under the problem: it says why the answer is
   right and what the common wrong approach gives.

To check every shipped solution still runs:

```bash
bash tools/check_solutions.sh              # both languages
bash tools/check_solutions.sh python       # one language
bash tools/check_solutions.sh r exercises  # one language, one directory
```

This rewrites each module with its solutions enabled (into a temporary
directory - your files are not modified) and executes it. It is how the
solutions are kept honest: code that is never run rots.


## 9. Module map

**A module's number is its `stats.md` topic number.** Topic 24 is
`bioinformatics/24_gwas_association`; Topic 36 is
`core/36_modern_multiple_testing`. To go the other way, open the module and
read its `Curriculum link` header. There is no lookup table to consult, and
the three exceptions (`00`, `28a`/`28b`, `34`) are noted in the tables below.

Because the numbers follow the document rather than the syllabus, they are
**not** the reading order - see [§7](#7-how-to-learn-from-this). The full
topic-to-module concordance lives in
[`stats.md`](../stats.md#module-map), generated by `tools/build_crossref.py` and
checked in CI by `tools/check_docs.py`.

### Foundations: `statsPy/foundations/`, `statsR/foundations/`

No prerequisites. Read alongside **Part 0** of `stats.md`.

| # | Module | Part 0 section | The idea |
|---|---|---|---|
| F1 | `variables_populations_samples` | §0.1-§0.3 | your data is evidence about the answer, not the answer |
| F2 | `probability_basics` | §0.4 | independence is the assumption biology breaks |
| F3 | `distributions` | §0.5 | each shape comes from a mechanism |
| F4 | `estimates_and_standard_errors` | §0.6 | SD describes the data; SE describes your knowledge |
| F5 | `confidence_intervals_and_pvalues` | §0.7-§0.8 | both are guarantees about a *procedure* |
| F6 | `connecting_variables` | §0.9 | adjusting for more variables is not safer |

### Core: `statsPy/core/`, `statsR/core/`

| # | Module | Note |
|---|---|---|
| `00` | `setup_and_environment` | setup and house rules; leans on Topic 35 |
| `01` | `study_design_and_estimands` | - |
| `02` | `data_structures_and_scales` | - |
| `03` | `exploratory_data_analysis` | - |
| `04` | `probability_and_sampling` | - |
| `05` | `estimation_and_intervals` | - |
| `06` | `hypothesis_tests_and_pvalues` | - |
| `07` | `ttests_ranks_permutation` | - |
| `08` | `multiple_testing` | - |
| `09` | `power_and_sample_size` | - |
| `10` | `correlation_and_dependence` | - |
| `11` | `linear_models` | - |
| `12` | `anova_and_contrasts` | - |
| `13` | `generalized_linear_models` | - |
| `14` | `mixed_models` | - |
| `15` | `missing_data_and_censoring` | - |
| `16` | `matrix_algebra` | - |
| `17` | `pca` | - |
| `18` | `distances_and_clustering` | - |
| `19` | `batch_effects` | - |
| `28a` | `survival_and_longitudinal` | Topic 28 part 1 - the machinery (`28b` applies it) |
| `31` | `prediction_and_validation` | - |
| `32` | `causal_inference` | - |
| `33` | `bayesian_and_shrinkage` | - |
| `34` | `diagnostics_and_reproducibility` | covers Topics 34 **and** 35 |
| `36` | `modern_multiple_testing` | - |
| `37` | `measurement_error_and_regression` | - |
| `38` | `meta_analysis` | - |
| `39` | `conformal_prediction` | - |
| `40` | `simulation_and_benchmarking` | - |

The number **is** the `stats.md` topic number, except for the three rows
noted above. There is no separate topic column because there is nothing
left for it to say.

### Applied: `statsPy/bioinformatics/`, `statsR/bioinformatics/`

| # | Module | The central trap |
|---|---|---|
| `20` | `bulk_rnaseq_differential_expression` | dispersion cannot be estimated per gene at n = 3 |
| `21` | `single_cell_pseudobulk` | cells are not replicates |
| `22` | `cytometry_differential_abundance` | cell proportions are compositional |
| `23` | `methylation_epigenomics` | beta values are heteroscedastic; use M-values |
| `24` | `gwas_association` | population structure is confounding |
| `25` | `proteomics_missing_values` | missingness depends on abundance (MNAR) |
| `26` | `microbiome_compositional` | you only ever observe proportions |
| `27` | `spatial_omics` | spots are not patients; space induces correlation |
| `28b` | `survival_biomarkers` | events, not patients; never dichotomise on a data-chosen cut-point |
| `29` | `gene_set_enrichment` | genes in a pathway are correlated |
| `30` | `networks_and_multiomics` | correlation networks find modules in pure noise |
| `41` | `trajectory_and_pseudotime` | the pseudotime was computed from the genes you test against it |
| `42` | `deconvolution_and_integration` | collinear cell types; over-correction; zero-inflation that is not there |
| `43` | `advanced_statistical_genetics` | the lead SNP is usually not the causal one |
| `44` | `power_and_design_for_omics` | the estimand decides the design, and the same budget gives different optima |
| `45` | `longitudinal_causal` | one covariate is a confounder and a mediator at once |
| `46` | `interpretation_and_foundation_models` | the top feature can be a pure batch proxy |

Numbered 20-30 and 41-46 because those are their `stats.md` topics;
they are read **after** the core track. `28b` is the applied half of
Topic 28, whose core half is `28a`.

### Exercises: `statsPy/exercises/`, `statsR/exercises/`

| # | Exercise | Combines | The brief |
|---|---|---|---|
| E1 | `design_audit` | 1, 7, 9, 14, 19 | A collaborator's *p* = 2e-12 from 120 cells. Find both errors. |
| E2 | `rnaseq_end_to_end` | 8, 13, 20, 29 | Build a DE pipeline and check every step, including the negative control. |
| E3 | `prediction_audit` | 18, 21, 31 | A signature with a large AUC and four leaks. Quantify each. |
| E4 | `causal_question` | 11, 15, 32, 34 | Does the drug work? One of the covariates will make your answer worse. |


## 10. Running the tests

```bash
bash tools/run_python_tests.sh                 # all 57 Python modules
bash tools/run_python_tests.sh foundations
bash tools/run_python_tests.sh core            # only statsPy/core
bash tools/run_python_tests.sh bioinformatics
bash tools/run_python_tests.sh exercises

bash tools/run_r_tests.sh                      # all 57 R modules
bash tools/run_r_tests.sh core
```

Output is a table of `MODULE / STATUS / SECONDS` and a non-zero exit code if
anything failed; per-module logs are left in `/tmp/<module>.log`.

These runners execute each module **as a learner first sees it**, with the
solutions still commented out. To execute the solutions as well, use
`tools/check_solutions.sh` ([§8](#8-how-to-solve-the-problems)).

A full run of everything takes roughly 40-70 minutes, most of it Docker
start-up rather than computation.

For a fast check that needs no Docker and no dependencies, run:

```bash
python3 tools/check_docs.py
```

It verifies that every Python module compiles, that every heading link,
footnote and relative file link in the documentation resolves, and that
`docs/index.html` is still in sync with the module headers. This is what runs
in CI on every push; the Docker suites are too slow for that.


## 11. Building the notebooks

```bash
bash tools/build_notebooks.sh                     # both languages, executed
bash tools/build_notebooks.sh python              # .py -> executed .ipynb
bash tools/build_notebooks.sh r                   # .R  -> .Rmd + rendered .nb.html
bash tools/build_notebooks.sh r F4                # only modules matching F4
bash tools/build_notebooks.sh all "" --no-execute # convert only (fast)
```

The notebooks are **executed** when built: every table and figure is embedded
under the cell that produced it, so a notebook can be read like a book before
running anything. Open `.ipynb` files in Jupyter or VS Code and `.nb.html`
files in any browser (or RStudio, which also extracts the `.Rmd`).

Both tracks use a **single-source literate format**, so the script and the
notebook can never disagree:

* **Python** uses [jupytext](https://jupytext.readthedocs.io/) *percent*
  format. `# %%` starts a code cell, `# %% [markdown]` a markdown cell. The
  `.py` file is valid Python and a valid notebook at the same time.
* **R** uses `knitr::spin`. Lines beginning `#'` become markdown, lines
  beginning `#+` set chunk options, everything else is code.

To work in the notebooks interactively, use `bash start.sh` (Python) or
`bash start.sh r` (R); see [§3](#3-starting-the-notebooks). To render one R
notebook to HTML without opening RStudio:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/work -w /work \
    learn-stats-r:1.0 Rscript -e "rmarkdown::render('statsR/notebooks/core/17_pca.Rmd')"
```

> **Edit the script, not the notebook.** Notebooks are regenerated and any
> edits made in them will be lost.

### Animations and web pages

```bash
python3 tools/extract_equations.py      # stats.md -> animations/equations/equations.json
bash tools/build_animations.sh          # render every video (about 15 minutes, 4 at a time)
bash tools/build_animations.sh equations 7.1 8.5   # only some equations
python3 tools/insert_animations.py      # place the equation videos in the modules
python3 tools/list_animations.py        # rewrite animations/README.md
python3 tools/build_html.py             # notebooks -> statsPy/html, statsR/html
```

The animations are made with [manimgx](https://manimgx.academa.ai) inside the
course's Python image (it draws on the CPU when there is no GPU); nothing is
installed on your computer. Each equation's picture, question and takeaway is
set in `animations/scenes/visual_specs.py`; the pictures themselves are the
functions in `animations/scenes/visuals*.py`. Check a scene without making a
video with `manimgx inspect` (it writes a storyboard and reports overlapping
or clipped text). The notebooks link to the videos rather than copying them
in, so open them from inside the course folder.


## 12. Reproducing the environment

Three files fully determine the environment; there is nothing else to install.

| File | Purpose |
|---|---|
| `env/requirements.txt` | Python packages, each with a lower bound and a comment saying why it is there |
| `env/r-packages.R` | R packages - this file is both the documentation and the installer, and **fails the build loudly** if anything is missing |
| `docker/Dockerfile.python`, `docker/Dockerfile.r` | the two images |

```bash
docker build -t learn-stats-py:1.0 -f docker/Dockerfile.python .
docker build -t learn-stats-r:1.0  -f docker/Dockerfile.r      .
```

Determinism:

* The R image is `rocker/r-ver:4.5.2`, which pins a **dated CRAN snapshot** -
  the same build produces the same package versions.
* The Python image sets `PYTHONHASHSEED=0` and `MPLBACKEND=Agg`, so figures
  render headlessly and iteration order is stable.
* Every module seeds its own generator explicitly. Reported numbers are
  reproducible run to run.

### If you would rather use conda

The Docker images are the supported path. For conda, one file sets up both
tracks (Python and R, from conda-forge):

```bash
conda env create -f env/environment.yml
conda activate statsbio
```

[`env/VERSIONS.md`](../env/VERSIONS.md) lists the exact package versions every
module and notebook was last run with.

You are then responsible for your own environment, and exact numbers may
differ slightly with different library versions.


## 13. Conventions used throughout

**Every module is self-contained.** Data is simulated inside the module from a
stated generative model, so you always know the truth and can measure how far
an estimate is from it. `data/raw/` is deliberately empty: nothing here
depends on a download that might disappear. For the real public dataset behind
each applied module, see [`data/README.md`](../data/README.md).

**Equations are numbered `(topic.index)`** and refer to `stats.md`. `eq. (1.8)`
is the design effect, in Topic 1.

**Wrong first, right second.** Modules show the naive analysis, measure the
damage, and then fix it. The numbers in the narration are the numbers the
script prints - if you change a seed, the text may no longer match, and that
is a feature: it means the prose was written against real output.

**The negative control is the point.** Many modules end by running the whole
pipeline on data with no signal. A method that cannot return "nothing" on
noise is not usable, no matter how good it looks on real data.

**One idea recurs more than any other.** The design effect

$$\mathrm{DE} = 1 + (m-1)\rho$$

appears in Topic 1 as pseudoreplication, in Topic 21 as cells within patients,
in Topic 27 as spots within tissue, and in Topic 29 as genes within a pathway
(`camera`'s variance inflation factor). It is the same equation every time.


## 14. Using real public data

Every module simulates its own data, so that the truth is known and the size
of each error can be *measured* rather than asserted. Once a module's lesson
has landed, the natural next step is to re-run it on the real dataset its
design was modelled on.

**[`data/README.md`](../data/README.md)** maps each applied module to its
canonical public dataset - `airway`/GSE52778 for bulk RNA-seq, Kang 2018
(GSE96583) for single-cell, Bodenmiller BCR-XL for cytometry, the Visium DLPFC
samples for spatial, TCGA for survival and multi-omics - with accessions,
loading code, and what to look for in each.

Keep both. Real data gives you the answer; a simulation with parameters
matched to it tells you what that answer can and cannot support.

## 15. The course map page

`docs/index.html` is a single page with all 57 modules, in two views:

* **Contents**: every module with its full title, grouped by reading stage
  (the order in [§7](#7-how-to-learn-from-this)) or by track, with a filter
  box that searches titles, descriptions and file names.
* **Course map**: one row per reading stage, one tile per module, labelled
  by its key only, so it fits a phone screen.

Select a module in either view to see its description, its files, what it
needs and what builds on it. The list marks its direct links ("needed first",
"builds on it") and fades unrelated modules; the map draws its direct
dependency links. On a phone the details open under the tapped row. The
address updates to `index.html#20` and so on, so a module can be linked
directly.

Open it directly:

```bash
xdg-open docs/index.html      # or: open docs/index.html
```

It is a single static file with no build step and no network calls apart from
the webfont, so it works from `file://`.

To publish it, go to **Settings, Pages** in the repository and set the source
to the `main` branch, `/docs` folder. GitHub then serves it at
`https://<user>.github.io/<repo>/`.

The page is generated from the module headers, exactly as the notebooks are, so
it cannot drift from the code. After adding or renaming a module:

```bash
python3 tools/build_site.py
```

That reads the title, curriculum link, description and `Core modules used`
line out of each `statsPy/**/*.py` header and rewrites `docs/index.html` from
`docs/_template.html`. It uses only the standard library.


## 16. Using it as a Claude skill

The whole course is also packaged as an Agent Skill, so that Claude can answer
bioinformatics statistics questions from this material: the unit of
replication, choosing and checking a model, DE and pseudobulk, multiple
testing, power, batch effects, GWAS and fine-mapping, compositional data,
survival, prediction and leakage, causal inference, and reviewing an analysis.

| Path | What it is |
|---|---|
| `skills/bioinformatics-statistics/` | the skill folder, ready to copy |
| `dist/bioinformatics-statistics.skill` | the same folder zipped, for upload |
| `skill_src/` | its hand-written sources: `SKILL.md` and the tested toolkit |
| `tools/build_skill.py` | regenerates the skill folder from the sources and the course |

Inside the skill:

| Part | Contents |
|---|---|
| `SKILL.md` | the analysis checklist Claude follows, and a router from question to topic |
| `references/stats/` | `stats.md` split into one file per Part 0 section, topic and appendix, so only the relevant topic is loaded |
| `references/decision-rules.md` | the "Decision rules" of all 46 topics in one list |
| `references/glossary.md`, `references/cheatsheet.md` | every definition and every numbered equation |
| `examples/python/`, `examples/r/` | all 57 module scripts in each language |
| `scripts/biostat_toolkit.py`, `scripts/biostat_toolkit.R` | about 50 small functions (BH, q-values, size factors, NB GLM, pseudobulk, CLR, PERMANOVA, Moran's I, fine-mapping, Kaplan-Meier, IPTW, meta-analysis, conformal, ...), each citing its equation, with self-tests |

**Install it.**

* *Claude Code*, for yourself on every project:
  `cp -r skills/bioinformatics-statistics ~/.claude/skills/`
* *Claude Code*, for one project only: copy it into that project's
  `.claude/skills/` directory.
* *Claude apps (claude.ai, desktop)*: Settings, Capabilities, Skills, upload
  `dist/bioinformatics-statistics.skill`.

The skill is then used automatically when a question matches its description;
you can also ask for it by name.

**Rebuild it** after editing `stats.md`, `glossary.md`, a module, or anything in
`skill_src/`:

```bash
python3 tools/build_skill.py          # regenerate the folder and dist/*.skill
python3 tools/build_skill.py --eqs    # also list every equation the toolkit cites

# run the toolkit self-tests
docker run --rm -v "$PWD":/work -w /work learn-stats-py:1.0 \
    python skills/bioinformatics-statistics/scripts/biostat_toolkit.py
docker run --rm -v "$PWD":/work -w /work learn-stats-r:1.0 \
    Rscript skills/bioinformatics-statistics/scripts/biostat_toolkit.R
```

The builder fails if any link or anchor inside the skill does not resolve, or
if the toolkit cites an equation number that `stats.md` does not have. It uses
only the Python standard library.


## 17. Troubleshooting

**`bash start.sh` says Docker is not running**: open Docker Desktop and wait
until it reports that it is running (on Linux: `sudo systemctl start docker`),
then run the command again.

**The browser did not open**: copy the address that `start.sh` printed into
your browser. It includes the access token for JupyterLab.

**Port 8888 or 8787 is already in use**: nothing to do; `start.sh` takes the
next free port and prints the address it chose.

**I changed a notebook and want the original back**: the executed originals
are in git, so `git checkout -- statsPy/notebooks/core/08_multiple_testing.ipynb`
(or the file you changed) restores it. Without git, download that file again
from GitHub.

**`docker: permission denied`**: your user is not in the `docker` group. Use
`sudo`, or add yourself: `sudo usermod -aG docker $USER` and log out and back
in.

**`Unable to find image 'learn-stats-py:1.0'`**: run `bash start.sh` once, which
builds it, or build the images by hand ([§4](#4-running-a-module-as-a-script)).
The tag must match exactly.

**Figures do not appear**: when a module runs as a plain script (for example
in the test runners) figures are saved, not displayed, because the containers
are headless; the path of each saved file is printed. They are written to
`results/python/<module>/` or `results/r/<module>/`; set `STATS_OUT` to change
the location. In the notebooks every figure also appears under its cell.

**A module writes nothing to `results/`**: check you mounted the repository
(`-v "$PWD":/work -w /work`) and that you are in the repository root.

**A test fails after I edited something**: read `/tmp/<module>.log`. The
runners keep the full output of every module.

**R cannot find a package**: rebuild `learn-stats-r:1.0`. `env/r-packages.R`
fails the build if a package is missing, so a successful build guarantees the
package set.

**A number in the prose does not match my output**: you changed a seed or a
parameter. The narration was written against the committed seeds.


## 18. Licence

This project is released under the **GNU General Public License, version 3**.
The full text is in [`LICENSE`](../LICENSE).

    Statistics for Bioinformatics, a runnable statistics curriculum.
    Copyright (C) 2026 Bhagesh Hunakunti

    This program is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the Free
    Software Foundation, either version 3 of the License, or (at your option)
    any later version.

    This program is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
    Public License for more details.

    You should have received a copy of the GNU General Public License along
    with this program. If not, see <https://www.gnu.org/licenses/>.

In short: you may use, study, change and redistribute this material, including
for teaching and for commercial work, provided that anything you distribute
based on it carries the same licence and ships its source.

SPDX identifier: `GPL-3.0-or-later`.
