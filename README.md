# [Statistics for Bioinformatics](https://bhagesh-h.github.io/Bioinformatics/): a runnable curriculum <img src="docs/logo/bioinformatics_logo.png" alt="Bioinformatics logo logo" width="180" align="right"/>

Learn statistics for biological data by running it. 57 notebooks, each in
Python and in R, take you from "what is a variable?" to RNA-seq, single-cell,
GWAS and survival analysis. Every notebook has already been run, so its
results and figures are there to read, and each one ends with
fill-in-the-blank problems with worked solutions.

You do not need to know Python, R or statistics to start.


## Get started

**1. Install Docker Desktop** from
<https://www.docker.com/products/docker-desktop/> and open it. It is the only
thing you install; everything else runs inside it.

**2. Download this course.** On GitHub press **Code**, then **Download ZIP**,
and unzip it.

**3. Open a terminal in the course folder and run:**

```bash
bash start.sh
```

Your browser opens on the first notebook. The first time takes about 10
minutes while the software is set up; after that it starts in seconds.

How to open a terminal in the folder:

| System | How |
|---|---|
| macOS | Open **Terminal**, type `cd ` (with a space), drag the course folder onto the window, press Enter |
| Linux | Right-click the course folder and choose **Open in Terminal** |
| Windows | Open the **Ubuntu** app (Docker Desktop uses it) and type `cd /mnt/c/Users/YOUR-NAME/Downloads/Bioinformatics-main` |

**Prefer R?** Run `bash start.sh r` instead. It opens the R notebooks in
RStudio, in your browser. The first time takes about half an hour.

**To stop**, press **Ctrl+C** in the terminal. Your work is saved in the
course folder; run the same command again to carry on.


## Using a notebook

- A notebook is a page of text and code. Click a code cell and press
  **Shift+Enter** to run it; the result appears underneath.
- You can read a notebook like a book first: every result is already there.
- The problems at the end have blanks. Replace `___` (Python) or `.___` (R)
  and run the cell. The worked solution is in the comment right below it,
  followed by an explanation.
- In RStudio, open a `.Rmd` file from the **Files** pane and press the green
  triangle at the top right of each code chunk.


## Where to begin

| If you are... | Start with |
|---|---|
| new to statistics | `foundations/F1` to `F6`, then `core/01` |
| comfortable with standard errors and p-values | `core/01_study_design_and_estimands` |
| here for one kind of data (RNA-seq, single-cell, GWAS, ...) | `core/01`, `08`, `13` and `19`, then your module in `bioinformatics/` |

The Python notebooks are in `statsPy/notebooks/` and the R notebooks in
`statsR/notebooks/`, each split into `foundations/`, `core/`,
`bioinformatics/` and `exercises/`.


## Reading material

- [`stats.md`](stats.md): the mathematics behind every notebook. Part 0
  assumes no mathematics at all.
- [`glossary.md`](glossary.md): every term, with a formula, a worked example
  and code in both languages.
- [`cheatsheet.md`](cheatsheet.md): all definitions and equations on one page.
- [`docs/index.html`](docs/index.html): a map of how the 57 modules connect.
- [`animations/`](animations/README.md): a short video for every numbered
  equation in `stats.md`, showing with moving shapes what it does. The
  notebooks play them next to the text.
- `statsPy/html/` and `statsR/html/`: every notebook as a web page, readable
  in any browser without installing anything (open `index.html`).


## Everything else

[`docs/GUIDE.md`](docs/GUIDE.md) has the details: what every file is, running
modules as scripts, the tests, rebuilding the notebooks, using conda instead of
Docker, using the course as a Claude skill, and troubleshooting.


## Licence

GNU General Public License, version 3 or later (`GPL-3.0-or-later`); see
[`LICENSE`](LICENSE). You may use, change and share this material, including
for teaching and commercial work, as long as what you share carries the same
licence.
