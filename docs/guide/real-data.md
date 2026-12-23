# Real data

Almost every module in this course simulates its own data. The exceptions are
case study C2, which analyses a real RNA-seq experiment, and case study C5, which
uses two real datasets. Simulating is a deliberate
choice, not a shortcut, and it is worth understanding before you swap in a
real dataset.

**Why the modules simulate.** The whole method of this course is to do the
wrong thing, *measure how wrong it is*, then do it properly and measure that
too. Measuring error requires knowing the truth - the real effect size, which
genes are truly differential, which patients truly benefit. Real data never
tells you that. A simulated cohort does, so statements like "the naive
estimate had the wrong sign" or "the realised false discovery proportion was
0.14 against a nominal 0.05" are *checked*, not asserted. Simulation also
keeps `data/raw/` empty, so nothing here breaks when a download moves or a
server goes offline.

**Why you should still use real data.** Simulated data is clean in ways real
data is not: real count matrices have stranger outliers, real batches are
messier, and real metadata is incomplete in informative ways. Once a module's
lesson has landed, re-running it on the real analogue is the best next step.

The real datasets are small, public, and stored in `data/real/`:

| Files | Used in | Source |
|---|---|---|
| `airway_counts.csv.gz`, `airway_samples.csv` | C2 | Himes et al. 2014, GEO GSE52778, from the Bioconductor package `airway`. Genes without a single count were removed. |
| the other files | C5 | see the case study |

Each
applied topic page has a "Real data to try" section naming the public
dataset its module is modelled on.

## Getting the data

Almost all of these ship as Bioconductor *experiment data* packages, which is
by far the easiest route: no manual download, no file formats to parse, and
the sample metadata arrives already attached to the assay.

They are **not** installed in `learn-stats-r:1.0`, because doing so would make
the image large and require network access at build time. To use them, add the
ones you want to `env/r-packages.R` and rebuild, or install into a running
container:

```r
# inside the R container
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("airway")
```

```bash
docker run --rm -it -v "$PWD":/work -w /work learn-stats-r:1.0 R
```

> Note that installing into a running container is temporary - it is lost when
> the container exits. For anything you will use repeatedly, add the package
> to `env/r-packages.R` and rebuild the image, so the environment stays
> reproducible. That is the whole point of `env/`.


## A script that does all of this for you

`tools/fetch_data.py` automates the whole routine: it installs the required
Bioconductor package inside the R container, loads the dataset, and writes it
to `data/raw/<key>/` as plain files any language can read.

```bash
python3 tools/fetch_data.py --list            # what is available
python3 tools/fetch_data.py --get airway      # one dataset
python3 tools/fetch_data.py --get airway kang18
```

Each dataset lands as `counts.csv.gz`, `coldata.csv`, `rowdata.csv`, the
original `object.rds` (if the package can be loaded), and a `PROVENANCE.txt` recording the package version
and the date of the download. Nothing is installed on the host: the script
shells out to `learn-stats-r:1.0` and runs as your own user, so the files it
writes are yours rather than root's.

`data/raw/` is gitignored, so downloaded data never enters the repository.
The keys map onto the sections below: `airway`, `kang18`, `bodenmiller`,
`minfi`, `snpstats`, `msdata`, `metagenomic`, `visium`, `lung`, `msigdb`,
`tcga`.

The first fetch of a dataset is slow, because the Bioconductor package has to
be installed into a throwaway container. If you intend to use one repeatedly,
add it to `env/r-packages.R` and rebuild the image instead.

## A caution

When you move to real data you lose the ground truth, and with it the ability
to check whether a method worked. Keep both: run the real analysis, then run
the module's simulation with parameters matched to what you measured in the
real data (sample size, dispersion, correlation, missingness rate). The
simulation tells you what your real analysis can and cannot detect.

That pairing - real data for the answer, matched simulation for the error
rate - is the most useful habit in this entire course.
