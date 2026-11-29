# [Statistics for Bioinformatics](https://bhagesh-h.github.io/Bioinformatics/) <img src="docs/logo/logo-photocopy.png" alt="" width="120" align="right"/>

Learn statistics for biological data by running it, in Python or R. The
course starts at "what is a variable?" and goes all the way to RNA-seq,
single-cell, EWAS, aging clocks, GWAS and survival analysis. Every idea is
built step by step in code, shown in a figure, and explained in plain words.

You do not need to know Python, R or statistics to start.

**Read it online:** <https://bhagesh-h.github.io/Bioinformatics/>. Every
notebook is there in Python and R, already run, with nothing to install. To
run and change the code yourself, follow the three steps below.


## Start in three steps

1. **Install Docker Desktop** from <https://www.docker.com/products/docker-desktop/>
   and open it. It is the only thing you install.
2. **Download this course**: on GitHub press **Code**, then **Download ZIP**,
   and unzip it.
3. **Open a terminal in the course folder and run:**

   ```bash
   bash start.sh
   ```

Your browser opens on the first notebook. The first start takes about 10
minutes while the software is set up; after that it takes seconds.

For the R notebooks (in RStudio) run `bash start.sh r` instead; the first
start takes longer. To stop, press **Ctrl+C**. Your work stays in the folder.

<details>
<summary>How do I open a terminal in the course folder?</summary>

| System | How |
|---|---|
| macOS | Open **Terminal**, type `cd ` (with a space), drag the course folder onto the window, press Enter |
| Linux | Right-click the course folder and choose **Open in Terminal** |
| Windows | Open the **Ubuntu** app (Docker Desktop uses it) and type `cd /mnt/c/Users/YOUR-NAME/Downloads/Bioinformatics-main` |

</details>


## Using a notebook

- A notebook is a page of text and code. Click a code cell and press
  **Shift+Enter** to run it; the result appears below.
- Every result is already there, so you can also read it like a book.
- Each notebook names its place in the reading order and a rough time at
  the top, and links to the next one at the bottom.


## Where to begin

| If you are... | Start with |
|---|---|
| new to statistics | `foundations/F1`, then follow the "Next" links |
| comfortable with standard errors and p-values | `core/01_study_design_and_estimands` |
| here for one kind of data (RNA-seq, single-cell, methylation, GWAS, ...) | `core/01`, `08`, `13`, `19`, then your notebook in `bioinformatics/` |

Python notebooks are in `statsPy/notebooks/`, R notebooks in
`statsR/notebooks/`. To build the web site on your own computer (in `html/`,
open `html/index.html`), run `bash tools/make_html.sh`.
[`STUDY.md`](STUDY.md) suggests how to work through a notebook and a 12-week
plan.


## Reading material

- [`stats.md`](stats.md): the mathematics behind every notebook. Part 0
  assumes no mathematics at all.
- [`glossary.md`](glossary.md): every term, in plain words, with an example.
- [`cheatsheet.md`](cheatsheet.md): all definitions and equations on one page.
- [`docs/GUIDE.md`](docs/GUIDE.md): what every file is, the reading order,
  running the tests, and troubleshooting.


## Licence

GPL-3.0-or-later; see [`LICENSE`](LICENSE).
