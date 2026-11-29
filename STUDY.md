# How to study this course

This page is about *how* to learn from the notebooks, not *what* is in them.
The order of the notebooks and their topics are in
[`docs/GUIDE.md`](docs/GUIDE.md#reading-order); every notebook also shows its
step in the reading order and a rough time at the top.

## One notebook, about 90 minutes

1. **Predict (5 minutes).** Read the "Where we are" section and the
   "What to take away" list at the end. Write down what you expect the main
   figure to show.
2. **Run it and note (40 minutes).** Run each cell. After each figure, write
   one sentence: what happened, and was your guess right?
3. **Break it (15 minutes).** Change one thing: the sample size, the effect
   size, the noise, the random seed. Note when the method stops working.
   Seeing a false-positive rate climb teaches more than reading about it.
4. **Explain it back (15 minutes).** Without looking, write five lines:
   the question, the model, the key assumption, the check for that
   assumption, and the trap.
5. **Connect (5 minutes).** Name the two earlier notebooks this one needs,
   and what it takes from each.

Steps 1, 3 and 4 feel slower than rereading. They are what makes the ideas
stay: testing yourself and spacing your study beat rereading and
highlighting in learning research (Dunlosky et al. 2013, *Psychological
Science in the Public Interest*).

## If you are short of time

Start with the five notebooks most others build on: **01** (study design),
**07** (t-tests and ranks), **08** (multiple testing), **11** (linear models)
and **13** (GLMs). Then add **19** (batch effects), **31** (prediction and
validation), **32** (causal inference) and **20** (RNA-seq), which show what
goes wrong most often in practice.

## A 12-week plan

About 5 hours a week. If you already code in Python or R, skim the code
explanations and spend the time on steps 3 and 4 above.

| Weeks | Notebooks | Focus |
|---|---|---|
| 1-2 | F1-F7, 00 | Variables, probability, standard errors, p-values, the maths bridge |
| 3-4 | 01-06 | Design, data types, looking at data, estimation and tests |
| 5 | 07, 47, 08, 09, C1 | Choosing a test; many tests; power |
| 6-7 | 10-13, 48, 49 | Correlation, linear models, ANOVA, GLMs, model choice, curves |
| 8 | 14, 50, 15 | Repeated measures, time series, missing data |
| 9 | 16-18, 51, 19 | Matrices, PCA, clustering, mixtures, batch effects |
| 10 | 28a, 31, 52, 32-34, C3, C4 | Prediction, trees, causal inference, Bayes, diagnostics |
| 11 | 36-40, 55, 20-24, 53, 54, 57, C2 | Modern methods, intervention studies, RNA-seq to EWAS and clocks |
| 12 | 25-30, 41-46, 56, C5 | Other assays, statistical genetics, real data |

## The eight ideas that keep coming back

The notebooks are many; the ideas are few. For any new dataset, ask these
eight questions.

| Idea | The question | Taught first in | A typical trap |
|---|---|---|---|
| Unit of replication | What is $n$? | F1, 01, 14 | Cells are not replicates (21); spots are not patients (27); repeated IDs (C5) |
| Distribution | What process made these numbers? | F3, 04, 13 | Counts that vary more than Poisson allows (13, 20) |
| Uncertainty | How well is this known? | F4, F5, 05 | Reading a p-value as the chance the null is true (06) |
| Many questions | How many tests did I run? | 08, 36 | Correlated outcomes counted as independent tests (55) |
| Borrowing strength | What can be pooled across genes or groups? | 14, 33 | Raw per-gene variances with 3 samples (20, 57) |
| Confounding and batch | What else could explain this? | F6, 01, 19 | Cell mix in an EWAS (53); population structure (24) |
| Leakage and validation | Will it hold on new data? | 31 | Choosing a model on the data that test it (48, 54) |
| Estimand | What exactly is being estimated? | 01, 32 | "Significant in men, not in women" (12); age acceleration as a difference (54) |

## Choosing a method: worked scenarios

Each line is a situation you will meet, with the choice and the reason.
Cover the right-hand columns and decide first, then compare.

| Situation | Method | Why (notebook) |
|---|---|---|
| Skewed marker, same 12 patients before and after | Wilcoxon signed-rank | Paired and skewed (47) |
| Test result yes/no, same patients before and after | McNemar | Paired yes/no; only discordant pairs count (47) |
| Four conditions on each of 8 donors | Friedman, or a mixed model | Donors are blocks (47, 14) |
| Four ordered plaque grades as the outcome | Proportional-odds model | Uses the order; do not bin and pairwise test (48) |
| RNA-seq counts, two groups, 6 vs 6 | NB GLM with shrunken dispersions (DESeq2) | Overdispersed counts, few samples (13, 20, 57) |
| 20,000 tests | Benjamini-Hochberg FDR | Many questions (08) |
| 20 correlated clocks | Bonferroni at $\alpha/M_e$ | Effective number of tests (55) |
| Cells from 3 donors per group | Pseudobulk per donor | The donor is the unit (21) |
| Pre/post trial with a control arm | ANCOVA on baseline | More power than change scores (55) |
| Pre/post with no control arm | No causal claim | Regression to the mean (37, 55) |
| Effect in men $p = 0.01$, women $p = 0.2$ | Test the interaction | The difference must be tested directly (12) |
| Sigmoid dose-response | 4PL curve, compare $\log EC_{50}$ across runs | Nonlinear model; experiments are the unit (49) |
| Daily measurements over weeks | Check autocorrelation; cosinor for rhythms | Neighbours are alike (50) |
| Two-humped marker | Gaussian mixture | Hidden groups (51) |
| Predicting a diagnosis from 300 features | Penalised regression or a forest, cross-validated | Validation discipline (31, 52) |
| Pictures of single cells | UMAP for looking; measure on the data | Embeddings distort sizes and distances (52) |

## Where to read more

- [`stats.md`](stats.md): the mathematics behind every notebook, with each
  symbol defined.
- [`glossary.md`](glossary.md): every term in plain words.
- [`cheatsheet.md`](cheatsheet.md): definitions and equations on one page.
- The *Points of Significance* series in *Nature Methods* gives short,
  one-idea readings for most topics.
