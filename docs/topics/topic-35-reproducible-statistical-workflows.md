# Topic 35: Reproducible statistical workflows

**Notebook:** `00` [Python](../../statsPy/notebooks/core/00_setup_and_environment.ipynb) | [R](../../statsR/notebooks/core/00_setup_and_environment.Rmd), step 8 of 74; `34` [Python](../../statsPy/notebooks/core/34_diagnostics_and_reproducibility.ipynb) | [R](../../statsR/notebooks/core/34_diagnostics_and_reproducibility.Rmd), step 39 of 74 in the [reading order](../guide/reading-order.md).

## The question

Can someone else - including you in a year - regenerate every number, figure and
decision from the raw data? Often not: of more than 9,000 published R files, 74%
stopped with an error in a clean environment.[^trisovic]

## Principles, with the statistical reason for each

**Separate immutable inputs from generated outputs.**

```
data/raw/        # read-only, never written by code, checksummed
data/derived/    # regenerable; safe to delete and rebuild
results/         # figures, tables; regenerable
```

If `results/` cannot be deleted and rebuilt by one command, the analysis is not
reproducible.

**Seeds.** Every stochastic step - [permutation](../terms/permutation-test.md) (4.12), [bootstrap](../terms/bootstrap.md) (5.12), [k-means](../terms/k-means-and-silhouette.md)
(18.10), t-SNE/UMAP (18.14), [MCMC](../terms/markov-chain-monte-carlo-mcmc.md), CV splits (31.3) - must be seeded, and the
seed recorded. Seeding once at the top of a script is not enough if execution
order can change; seed at the point of use for anything you will report.
Parallel execution requires a parallel-safe RNG (R: `RNGkind("L'Ecuyer-CMRG")`;
Python: spawn child `Generator`s from a `SeedSequence`) - otherwise workers
silently share or duplicate streams.

**Environment capture.** Record R/Python version, every package version, and the
OS. `sessionInfo()` / `pip freeze` in the output, a lockfile in the repo
(`renv.lock`, `requirements.txt`), and a container image for the strong
guarantee. Statistical results *do* change across versions - default
`p.adjust` methods, RNG algorithms, optimiser defaults and package internals all
shift.

**Annotation provenance.** [Gene sets](../terms/gene-set-and-enrichment.md), genome builds and annotation databases are
versioned data. "GO enrichment" without the GO release date and the
organism-annotation version is not reproducible, and results change materially
between releases.

**Literate analysis.** Keep narrative, code and output together (`.Rmd`/`.qmd`,
Jupyter). A figure in a slide deck with no code path to the raw data is an
orphan. Parameterised reports let one document serve many datasets.

**Testing statistical code.** Unit tests for analysis code are different from
software tests - test *properties*:

- **Known-answer:** your permutation [t-test](../terms/t-test.md) reproduces `t.test` on a fixed seed;
  your from-scratch OLS matches `lm` to $10^{-10}$.
- **Invariance:** results are unchanged by row permutation of the input; scaling
  the outcome scales coefficients predictably.
- **Alignment:** assert (2.1) - sample identifiers match between assay and
  metadata - at every join. Check gene names too: 30.9% of papers with gene lists in
  Excel files had names that Excel had changed.[^abeysooriya]
- **Null calibration:** under a simulated null, the false-positive rate is
  $\approx\alpha$ (34.x).
- **Boundary:** zero counts, single-sample groups, all-missing features, and
  constant features do not crash or silently return nonsense.

**Machine-readable results.** Write result tables as CSV/TSV/Parquet with the
full statistic vector (estimate, SE, statistic, raw p, adjusted p, n), not just
the filtered significant rows. Someone will want to re-threshold, meta-analyse,
or run a competitive gene-set test - all of which need the complete vector
(Topic 29).

## Decision rules

1. One command rebuilds everything from `data/raw/`.
2. Seed everything stochastic, at the point of use; record the seeds.
3. Pin the environment; ship a container.
4. Version-stamp annotations and gene sets.
5. Export full statistic tables, not filtered lists.
6. Test properties, calibration and alignment - not just that the code runs.

## Why this topic matters

Build analyses so that data provenance, software versions, parameters, random seeds, environments, and outputs can be audited and regenerated. The goal is not merely rerunning code, but reproducing the statistical decisions that generated each claim.

### What it covers

- Project structure separating raw data, metadata, derived data, results, and reports.
- Data dictionaries and schema validation.
- Version control and atomic commits.
- Dependency locking and environment capture.
- Workflow orchestration and dependency graphs.
- Parameterized reports and literate analysis.
- Random seeds and deterministic versus nondeterministic algorithms.
- Unit tests for transformations and statistical helper functions.
- Continuous integration for analysis checks.
- Machine-readable result tables.
- Session and package-version recording.
- Provenance for annotation databases and gene sets.
- Containers and portable execution.
- Privacy, controlled-access data, and publishable derived outputs.

CRAN task views provide maintained maps of relevant R packages but explicitly do not endorse a single "best" package, reinforcing the need to select methods by [estimand](../terms/estimand.md), assumptions, and data structure rather than popularity.[^46]

### Data to practise on

- A complete public Bioconductor experiment dataset.
- An analysis combining raw assay data, metadata, and annotation.
- A multi-stage workflow with quality control, modelling, enrichment, and reporting.

### What you should be able to decide

- Make every table and figure traceable to inputs and parameters.
- Separate immutable raw data from generated outputs.
- Preserve enough metadata to rerun an analysis after package or annotation updates.
- Test analytical assumptions and data alignment automatically.

## Sources

[^46]: [Task Views](https://cran.r-project.org/web/views/)
[^trisovic]: Trisovic A, Lau MK, Pasquier T, Crosas M (2022). A large-scale study on research code quality and execution. *Scientific Data* 9:60. [doi](https://doi.org/10.1038/s41597-022-01143-6)
[^abeysooriya]: Abeysooriya M, Soria M, Kasu MS, Ziemann M (2021). Gene name errors: lessons not learned. *PLoS Computational Biology* 17(7):e1008984. [doi](https://doi.org/10.1371/journal.pcbi.1008984)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 34: Model diagnostics and sensitivity analysis](topic-34-model-diagnostics-and-sensitivity-analysis.md) | Next: [Topic 36: Multiple testing beyond Benjamini-Hochberg](topic-36-multiple-testing-beyond-benjamini-hochberg.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
