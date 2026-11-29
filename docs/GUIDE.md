# Guide to the course

The [README](../README.md) gets you started. This guide explains what every
part of the repository is, the reading order, and how to run, test and
rebuild things.

## Contents

1. [What is in here](#1-what-is-in-here)
2. [Reading order](#reading-order)
3. [Starting the notebooks](#3-starting-the-notebooks)
4. [Running a module as a script](#4-running-a-module-as-a-script)
5. [How a module is laid out](#5-how-a-module-is-laid-out)
6. [The course library](#6-the-course-library)
7. [Running the tests and checks](#7-running-the-tests-and-checks)
8. [Rebuilding notebooks and web pages](#8-rebuilding-notebooks-and-web-pages)
9. [The software environment](#9-the-software-environment)
10. [Real data](#10-real-data)
11. [Troubleshooting](#11-troubleshooting)


## 1. What is in here

<!-- BEGIN crossref:facts -->
| What | Count |
|---|---|
| foundation notebooks | 7 |
| core modules | 37 |
| applied (bioinformatics) modules | 21 |
| case studies | 5 |
| notebooks in each language | 70 |
| topics in stats.md | 57 |
| numbered equations in stats.md | 481 |
| glossary entries | 231 |
| course library files per language | 19 |
<!-- END crossref:facts -->

| Path | What it is |
|---|---|
| `statsPy/`, `statsR/` | The course: each module as a plain script (`foundations/`, `core/`, `bioinformatics/`, `case_studies/`), the course library (`biostat/`), the shared helpers (`course.py`, `course.R`) and the executed notebooks (`notebooks/`) |
| [`stats.md`](../stats.md) | The mathematics behind every module. Part 0 assumes no maths; each topic gives the question, the key equations with every symbol defined, and decision rules |
| [`glossary.md`](../glossary.md) | Plain-language definitions with a formula and an example |
| [`cheatsheet.md`](../cheatsheet.md) | Definitions and equations on one page (generated) |
| [`STUDY.md`](../STUDY.md) | How to study: a routine per notebook, a 12-week plan, the eight recurring ideas, method-choice scenarios |
| [`CURRICULUM.md`](../CURRICULUM.md) | The design of the curriculum: what each topic is for and how topics depend on each other |
| `docs/` | This guide, the design of the web site's home page (`_template.html`) and the figures used in `stats.md` and the glossary |
| `data/real/` | Two small real datasets used by case study C5 |
| `docker/`, `env/` | The software images and their package lists |
| `tools/` | Test runners and the generators for notebooks, the library, the web site and tables |

Each module exists twice, once in Python and once in R, with the same
sections, the same story and the same figures. The scripts are the source;
the notebooks are generated from them and already run, so every result and
figure is there to read.


## Reading order

The module numbers follow the topics of `stats.md`, not the order to read
them in. Every notebook states its step in this order at the top, with a
rough time, and links to the next one at the bottom.

<!-- BEGIN crossref:reading-order -->
| Stage | Modules, in order | Case study |
|---|---|---|
| Absolute basics | `F1` `F2` `F3` `F4` `F5` `F6` `F7` | - |
| Foundations | `00` `01` `02` `03` `04` `05` `06` `07` `47` `08` `09` | `C1` design audit |
| Models | `10` `11` `12` `13` `48` `49` `14` `50` `15` | - |
| High-dimensional | `16` `17` `18` `51` `19` | - |
| Inference and validation | `28a` `31` `52` `32` `33` `34` | `C3` prediction audit, `C4` causal question |
| Modern core methods | `36` `37` `55` `38` `39` `40` | - |
| Applied assays | `20` `21` `22` `23` `24` `53` `54` `57` `25` `26` `27` `28b` `29` `30` | `C2` RNA-seq end to end |
| Advanced applied | `41` `42` `43` `56` `44` `45` `46` | `C5` real data, real problems |
<!-- END crossref:reading-order -->

[`STUDY.md`](../STUDY.md) has a short path for readers in a hurry and a
12-week plan.


## 3. Starting the notebooks

```bash
bash start.sh          # Python notebooks, in JupyterLab
bash start.sh r        # R notebooks, in RStudio
bash start.sh stop     # stop them (Ctrl+C in the start window does the same)
```

`start.sh` checks that Docker is running, builds the image the first time
(`learn-stats-py:1.0`, or `learn-stats-r:1.0` plus a thin RStudio layer),
starts the server with this folder mounted so your work is saved here, picks
a free port (from 8888 or 8787), and opens your browser.

Both servers listen on `127.0.0.1` only, so no other computer can reach them.
`NO_BROWSER=1 bash start.sh` prints the address instead of opening a browser
(useful over SSH with `ssh -L 8888:127.0.0.1:8888`). On Windows, run it from
the Ubuntu (WSL) terminal that Docker Desktop uses.

Without the script:

```bash
docker run --rm -p 127.0.0.1:8888:8888 --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e MPLCONFIGDIR=/tmp -v "$PWD":/work -w /work \
    learn-stats-py:1.0 jupyter lab --ip=0.0.0.0 --no-browser
```

To read without running anything, use the web site,
<https://bhagesh-h.github.io/Bioinformatics/>: every notebook in both
languages, already run, plus the reading material.


## 4. Running a module as a script

Every module also runs top to bottom as a script and prints its results:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
    -v "$PWD":/work -w /work/statsPy/core learn-stats-py:1.0 \
    python 13_generalized_linear_models.py

docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$PWD":/work -w /work/statsR/core learn-stats-r:1.0 \
    Rscript 13_generalized_linear_models.R
```

Figures are saved under `results/python/<module>/` and `results/r/<module>/`
(set `STATS_OUT` to change this). The numbers quoted in the text match the
committed random seeds; change a seed and they change too.


## 5. How a module is laid out

Every module follows the same plan, so you always know where you are:

1. **Header**: the matching `stats.md` topic and equations, the modules it
   assumes, its step in the reading order, and the next module.
2. **Where we are**: how this module follows from the earlier ones.
3. **What you will learn**: the statistics and the code ideas, side by side.
4. **Setup**: the packages, each imported once with a comment saying what it
   is for. Every call names its package (`np.mean`, `stats::sd`).
5. **Numbered sections**: an explanation with the equation and every symbol
   defined, a function built for the job (often saved into the course
   library), a call to it, a figure, and a "What you see" paragraph.
   Worked examples sit inside the section they belong to.
6. **What to take away**: the main points in a short list.

The scripts use [jupytext](https://jupytext.readthedocs.io) percent format in
Python (`# %%` cells) and `knitr::spin` format in R (`#'` text, `#+` chunks).
Edit the scripts, never the notebooks: the notebooks are regenerated.


## 6. The course library

Functions that later modules reuse are written once, in the module that
explains them, in a cell that starts with

```text
# Saved in the course library as biostat/<file>.py     (or .R)
```

`tools/build_library.py` copies those cells into `statsPy/biostat/` and
`statsR/biostat/`, so a later module can call `models.LinearModel(...)` or
`testing$bh_adjust(...)`. R library code names every package (`stats::sd`);
`tools/check_library.R` checks that.

```bash
python3 tools/build_library.py            # rebuild the library files
python3 tools/build_library.py --check    # are they up to date?
```


## 7. Running the tests and checks

```bash
bash tools/run_python_tests.sh            # run every Python module
bash tools/run_r_tests.sh                 # run every R module
bash tools/run_python_tests.sh core       # only one folder
python3 tools/check_docs.py               # fast documentation checks (no Docker)
```

The runners report PASS or FAIL per module and keep each module's output in
`/tmp/<module>.log`. `check_docs.py` checks that Python compiles, that links
resolve, that module numbers match topics, that every equation is explained,
and that the generated tables, glossary links, cheat sheet, course map and
reading-order lines are up to date. When it says something is stale, run the
tool it names:

```bash
python3 tools/build_crossref.py           # reading order, tables, facts, header lines
python3 tools/link_glossary.py            # glossary links in stats.md
python3 tools/link_glossary.py --modules  # glossary links in the modules
python3 tools/build_cheatsheet.py         # cheatsheet.md
python3 tools/build_site.py               # the site's home page, html/index.html
```


## 8. Rebuilding notebooks and web pages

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
pages (`.nb.html`) and the `html/` folder are built, not committed, to keep the
repository small; the R `.Rmd` sources are committed.

**The web site.** `tools/build_html.py` writes the whole site into `html/`:
the home page (the list of topics, from `docs/_template.html`), every
notebook in Python and R, and `stats.md`, the glossary, the cheat sheet,
`STUDY.md`, `CURRICULUM.md` and this guide as pages. On every push to `main`,
the `site` workflow (`.github/workflows/site.yml`) runs the R notebooks,
builds the site the same way and publishes it on GitHub Pages. In the
repository settings, Pages must use "GitHub Actions" as its source.


## 9. The software environment

| File | What it sets |
|---|---|
| `env/requirements.txt` | Python packages, each with a lower bound and a comment |
| `env/r-packages.R` | the main R packages; the build fails if any is missing |
| `env/r-packages-extra.R` | extra R packages in their own layer (UMAP, t-SNE, glmnet, limma, DESeq2) |
| `docker/Dockerfile.python`, `docker/Dockerfile.r`, `docker/Dockerfile.rstudio` | the images |

```bash
docker build -t learn-stats-py:1.0 -f docker/Dockerfile.python .
docker build -t learn-stats-r:1.0  -f docker/Dockerfile.r      .
```

The R image starts from `rocker/r-ver`, which pins a dated CRAN snapshot.
Every module sets its own random seed. Conda users can try
`conda env create -f env/environment.yml`; exact numbers may then differ
slightly.


## 10. Real data

Modules simulate their data so that the truth is known and every claim can
be checked. Case study C5 works on two real public datasets in `data/real/`.
[`data/README.md`](../data/README.md) lists, for each applied module, a
public dataset it is modelled on and how to get it.


## 11. Troubleshooting

**`start.sh` says Docker is not running**: open Docker Desktop and wait until
it is running (on Linux: `sudo systemctl start docker`), then try again.

**The browser did not open**: copy the address `start.sh` printed, including
the token.

**`docker: permission denied`**: add yourself to the `docker` group
(`sudo usermod -aG docker $USER`, then log out and in), or use `sudo`.

**I changed a notebook and want the original back**:
`git checkout -- <path to the notebook>`.

**A number in the text does not match my output**: a seed or a parameter was
changed; the text matches the committed seeds.

**A test fails after an edit**: read `/tmp/<module>.log`.
