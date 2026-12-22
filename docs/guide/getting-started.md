# Getting started

You do not need to know Python, R or statistics to start.

**Read it online:** <https://bhagesh-h.github.io/Bioinformatics/>. Every
notebook is there in Python and R, already run, with nothing to install. To
run and change the code yourself, follow the three steps below.

## Three steps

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

## Opening a terminal in the course folder

| System | How |
|---|---|
| macOS | Open **Terminal**, type `cd ` (with a space), drag the course folder onto the window, press Enter |
| Linux | Right-click the course folder and choose **Open in Terminal** |
| Windows | Open the **Ubuntu** app (Docker Desktop uses it) and type `cd /mnt/c/Users/YOUR-NAME/Downloads/Bioinformatics-main` |

## Using a notebook

- A notebook is a page of text and code. Click a code cell and press
  **Shift+Enter** to run it; the result appears below.
- Every result is already there, so you can also read it like a book.
- Each notebook names its place in the reading order and a rough time at
  the top, and links to the next one at the bottom.
- Python notebooks are in `statsPy/notebooks/`, R notebooks in
  `statsR/notebooks/`.

## Where to begin

| If you are... | Start with |
|---|---|
| new to statistics | [0.2 Variables](../topics/basics-02-variables-the-things-you-measure.md) and notebook `foundations/F1`, then follow the "Next" links |
| comfortable with standard errors and p-values | [Topic 1](../topics/topic-1-statistical-thinking-for-biological-experiments.md) and notebook `core/01_study_design_and_estimands` |
| here for one kind of data (RNA-seq, single-cell, methylation, GWAS, ...) | notebooks `core/01`, `08`, `13`, `19`, then your notebook in `bioinformatics/` |

Next: [how to study](how-to-study.md).
