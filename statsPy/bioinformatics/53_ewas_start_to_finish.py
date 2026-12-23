# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---


# %% [markdown]
# # Module 53: An epigenome-wide association study, start to finish
#
# **Curriculum link:** Topic 53, equations (53.1)-(53.10)
# ([Topic 53](../../../docs/topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md))
# **Assumes:** `08`, `11`, `23`, `24`, `38`, `47`.
# **Reading order:** step 54 of 74, about 120 minutes.
#
# **Next:** [Applied 28b Survival analysis with molecular biomarkers](28b_survival_biomarkers.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 23 covered the units of methylation data (beta and M values) and
# cell-type adjustment. Module 24 covered genomic inflation in [GWAS](../../../docs/terms/gwas.md), Module 38
# [meta-analysis](../../../docs/terms/meta-analysis.md), and Module 47 the [sign test](../../../docs/terms/sign-test.md). Papers on clonal haematopoiesis
# (CHIP) and methylation chain all of these together (Uddin et al. 2022;
# Kirmani et al. 2025): one regression per [CpG](../../../docs/terms/cpg.md), a check of inflation,
# replication in a second cohort, a meta-analysis, and an [enrichment](../../../docs/terms/gene-set-and-enrichment.md) test.
# This module runs that chain once, on simulated data where we know the truth,
# and stops at the two places where it most often goes wrong: correcting
# inflation that is real signal, and testing enrichment against the wrong
# background.
#
# CHIP means that one blood stem cell with a mutation in a leukaemia gene has
# grown into a clone, in a person without blood cancer. It is rare below age
# 40 and found in about 10% of people aged 70 to 79 (Jaiswal et al. 2014).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | one [linear model](../../../docs/terms/linear-regression.md) per CpG, all at once with matrices, eq. (53.1) | `np.linalg.lstsq` on a whole matrix |
# | genomic inflation $\lambda$, and why it overcorrects in an [EWAS](../../../docs/terms/ewas.md), eq. (53.2) | |
# | an empirical null from the centre of the z-values, eq. (53.3) | |
# | replication by [FDR](../../../docs/terms/false-discovery-rate.md) and direction; inverse-variance meta-analysis, eq. (53.4) | |
# | enrichment against a matched background, eq. (53.5) | [permutation](../../../docs/terms/permutation-test.md) within bins |
# | detecting a clone from reads, and [misclassified](../../../docs/terms/misclassification.md) carriers, eqs. (53.6)-(53.7) | `stats.binom.sf` |
# | genomic control per cohort; cohorts that share people, eqs. (53.8)-(53.9) | |
# | comparing two EWAS; [eQTM](../../../docs/terms/eqtm-and-mqtl.md) on [residuals](../../../docs/terms/residual.md), eq. (53.10) | a projection matrix with `np.linalg.pinv` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions
import course                            # course helpers: course.show(), course.check()
from biostat import plots, testing       # course library

course.setup("53_ewas_start_to_finish")
rng = np.random.default_rng(53)

# %% [markdown]
# ## 1. The data: two cohorts, 3,000 CpGs
#
# Each person has an age, a sex, a processing batch, a neutrophil fraction
# (blood cell mix; in real studies it is estimated from the methylation data
# themselves, Houseman et al. 2012), and CHIP status (about 10% carry it, more
# often when older; in the two cohorts of Uddin et al. 2022 it was 5% and
# 15%). Methylation, on the [M-value](../../../docs/terms/beta-value-and-m-value.md) scale, depends on age at many CpGs, on
# neutrophil fraction at many CpGs, and on CHIP at 150 CpGs (5%). CHIP also
# raises the neutrophil fraction, so cell mix is a [confounder](../../../docs/terms/confounder.md) (Topic 23). Real
# CpGs also differ in their mean level; at intermediate levels (near 50%
# methylated) a CpG has more room to move, and we let effects be larger there.

# %%
n_cpgs = 3000
mean_level = rng.uniform(-4, 4, n_cpgs)                   # M-value of each CpG; 0 means 50% methylated
room = 1 - np.abs(mean_level) / 4                         # 1 at intermediate levels, 0 at the extremes
age_effect = rng.normal(0, 0.02, n_cpgs)
cell_effect = rng.normal(0, 2.0, n_cpgs)
chip_effect = np.zeros(n_cpgs)
chip_targets = rng.choice(n_cpgs, 150, replace=False)
chip_effect[chip_targets] = rng.choice([-1, 1], 150) * rng.uniform(0.3, 0.6, 150) * 2 * room[chip_targets] ** 2


def cohort(n, rng):
    """One cohort: covariates and a CpG x person matrix of M-values."""
    age = rng.uniform(40, 85, n)
    chip = (rng.random(n) < 0.03 + 0.003 * (age - 40)).astype(float)
    neutrophils = np.clip(0.55 + 0.08 * chip + rng.normal(0, 0.06, n), 0.2, 0.9)
    sex = rng.integers(0, 2, n).astype(float)
    batch = rng.integers(0, 3, n)
    batch_shift = rng.normal(0, 0.15, (n_cpgs, 3))
    noise = rng.normal(0, 0.5, (n_cpgs, n))
    M = (mean_level[:, None] + np.outer(age_effect, age - 60) + np.outer(cell_effect, neutrophils - 0.55)
         + np.outer(chip_effect, chip) + batch_shift[:, batch] + noise)
    covariates = pd.DataFrame({"chip": chip, "age": age, "sex": sex, "batch": batch, "neutrophils": neutrophils})
    return covariates, M


discovery, M_discovery = cohort(400, rng)
replication, M_replication = cohort(300, rng)
print(f"discovery: {len(discovery)} people, {discovery.chip.mean():.0%} with CHIP;  "
      f"replication: {len(replication)} people, {replication.chip.mean():.0%} with CHIP")

# %% [markdown]
# ## 2. One regression per CpG, all at once
#
# For each CpG $j$ the model is a linear model (Module 11) (eq. (53.1)):
#
# $$M_{ij} = \beta_{0j} + \beta_{1j}\,\text{CHIP}_i + \boldsymbol\gamma_j^\top \mathbf c_i + \varepsilon_{ij}$$
#
# where $M_{ij}$ is the M-value of CpG $j$ in person $i$, $\beta_{1j}$ the
# CHIP effect we test, and $\mathbf c_i$ the [covariates](../../../docs/terms/covariate.md) (age, age$^2$, sex,
# batch, neutrophils). The [design matrix](../../../docs/terms/design-matrix.md) is the same for every CpG, so all
# 3,000 fits are one matrix calculation: $\hat{\mathbf B} =
# (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf M^\top$. We fit it twice,
# with and without the neutrophil fraction.

# %%
# Saved in the course library as biostat/epigenome.py
def per_feature_regression(X, Y, coefficient=1):
    """Least squares of every row of Y (features x samples) on the same design X
    (eq. (53.1)). Returns the estimate, SE, t and p of one coefficient per feature."""
    X = np.asarray(X, dtype=float)
    beta = np.linalg.lstsq(X, Y.T, rcond=None)[0]                     # p x features
    residuals = Y.T - X @ beta
    df = X.shape[0] - X.shape[1]
    sigma2 = np.sum(residuals ** 2, axis=0) / df
    xtx_inverse = np.linalg.inv(X.T @ X)
    se = np.sqrt(sigma2 * xtx_inverse[coefficient, coefficient])
    t = beta[coefficient] / se
    return pd.DataFrame({"estimate": beta[coefficient], "se": se, "t": t, "p": 2 * stats.t.sf(np.abs(t), df)})


def ewas_design(covariates, adjust_cells=True):
    """Design matrix: intercept, CHIP, age, age^2, sex, batch dummies (and neutrophils)."""
    age = covariates.age - 60
    columns = [np.ones(len(covariates)), covariates.chip, age, age ** 2, covariates.sex,
               (covariates.batch == 1).astype(float), (covariates.batch == 2).astype(float)]
    if adjust_cells:
        columns.append(covariates.neutrophils)
    return np.column_stack(columns)

# %%
adjusted = per_feature_regression(ewas_design(discovery), M_discovery)
unadjusted = per_feature_regression(ewas_design(discovery, adjust_cells=False), M_discovery)
is_target = np.isin(np.arange(n_cpgs), chip_targets)
for label, result in [("without cell adjustment", unadjusted), ("with cell adjustment", adjusted)]:
    hits = testing.bh_adjust(result.p) < 0.05
    print(f"{label:>24}: {hits.sum()} CpGs at FDR 5%, of which {np.sum(hits & ~is_target)} are not CHIP targets")

# %% [markdown]
# `np.linalg.lstsq(X, Y.T)` solves all 3,000 [least-squares](../../../docs/terms/least-squares.md) problems at once,
# one column of `Y.T` per CpG. **What you see.** Without the neutrophil
# fraction, many CpGs that respond only to cell mix look like CHIP hits,
# because CHIP carriers have more neutrophils. With it, the false hits
# mostly disappear.

# %% [markdown]
# ## 3. Inflation: is it bias or signal?
#
# Module 24 measured inflation with $\lambda$ (eq. (53.2)):
#
# $$\lambda = \frac{\operatorname{median}(z_j^2)}{0.455}$$
#
# where $z_j$ is the z-value of CpG $j$ (here the t-value) and 0.455 the
# median of a $\chi^2_1$ variable. In a GWAS most [SNPs](../../../docs/terms/snp.md) have no effect, so
# $\lambda > 1$ signals [bias](../../../docs/terms/bias.md). In an EWAS of age, smoking or CHIP, *many* CpGs
# truly change, which also pushes the median up. Van Iterson et al. (2017)
# make the same point: $\lambda$ is not a valid measure of inflation when many
# small effects are real, and in an EWAS that is the rule, not the exception.
# Dividing every $z^2$ by $\lambda$ (genomic control, Devlin and Roeder 1999)
# then removes real signal.
#
# A gentler tool estimates the null from the **centre** of the z-values,
# where null CpGs should dominate (Efron's empirical null). Take the middle
# half of the z-values, estimate their centre $\mu_0$ and spread
# $\sigma_0$, and rescale (eq. (53.3)):
#
# $$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}$$
#
# The `bacon` package does a more careful version of this (van Iterson et al.
# 2017). The question is whether a correction helps, and the answer depends on
# *why* the z-values are inflated. We compare two situations with $\lambda$
# above 1: **bias** (the model without cell adjustment) and **real widespread
# signal** (we add a small true CHIP effect to 40% of CpGs; the 40% is our
# choice).

# %%
# Saved in the course library as biostat/epigenome.py
def genomic_lambda(z):
    """Genomic inflation factor (eq. (53.2))."""
    return np.median(np.asarray(z) ** 2) / stats.chi2.ppf(0.5, 1)


def empirical_null(z):
    """Centre and spread of the null from the middle half of the z-values
    (eq. (53.3)): median, and interquartile range / 1.349."""
    z = np.asarray(z)
    q25, q50, q75 = np.quantile(z, [0.25, 0.5, 0.75])
    return q50, (q75 - q25) / 1.349

# %%
widespread_effect = chip_effect + np.where(rng.random(n_cpgs) < 0.4, rng.normal(0, 0.08, n_cpgs), 0)
M_widespread = M_discovery + np.outer(widespread_effect - chip_effect, discovery.chip)
widespread = per_feature_regression(ewas_design(discovery), M_widespread)
scenarios = [("bias: cells not adjusted", unadjusted, chip_effect), ("real widespread signal", widespread, widespread_effect)]
rows = []
for label, result, truth in scenarios:
    z = result.t.values
    centre, spread = empirical_null(z)
    raw_hits = testing.bh_adjust(result.p.values) < 0.05
    corrected_hits = testing.bh_adjust(2 * stats.norm.sf(np.abs((z - centre) / spread))) < 0.05
    rows.append({"situation": label, "lambda": genomic_lambda(z),
                 "hits": raw_hits.sum(), "false hits": np.sum(raw_hits & (truth == 0)),
                 "hits after correction": corrected_hits.sum(),
                 "false hits after correction": np.sum(corrected_hits & (truth == 0))})
course.show_table(pd.DataFrame(rows), digits=3)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
for ax, (label, result, truth) in zip(axes, scenarios):
    expected = -np.log10((np.arange(1, n_cpgs + 1) - 0.5) / n_cpgs)
    ax.scatter(expected, -np.log10(np.sort(result.p.values)), s=4, color=plots.PALETTE["blue"])
    ax.plot([0, expected.max()], [0, expected.max()], color="black", linestyle="--")
    ax.set_xlabel("expected -log10 p")
    ax.set_ylabel("observed -log10 p")
    ax.set_title(f"{label}: lambda = {genomic_lambda(result.t):.2f}")
course.show(fig, "qq_inflation")

# %% [markdown]
# **What you see.** Both QQ plots lift off the diagonal and both have
# $\lambda$ above 1, but for opposite reasons. When the inflation is
# bias (cell mix not adjusted), most hits are false, and the correction
# removes many of them. When the inflation is real signal, the hits are true
# (CpGs with any real CHIP effect count as true here), and the correction
# throws true hits away. An inflated QQ plot and a $\lambda$ above 1 look
# the same whatever their cause: **no correction can tell bias from
# widespread signal on its own**. Remove bias by design (cell adjustment, batch, matched samples),
# use $\lambda$ as a warning, and report results with and without any
# correction.

# %% [markdown]
# ## 4. Replication and meta-analysis
#
# Hits in the discovery cohort are checked in the replication cohort two
# ways: is each one significant there (FDR over the replicated set), and do
# the directions agree more than chance would allow (the sign test of
# Module 47)? Finally the two cohorts are combined CpG by CpG with the
# fixed-effect inverse-variance meta-analysis of Module 38 (eq. (53.4)):
#
# $$\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \quad w_k = \frac{1}{\text{SE}_k^2}, \quad \text{SE}_{\text{meta}} = \Big(\sum_k w_k\Big)^{-1/2}, \quad Q = \sum_k w_k\big(\hat\beta_k - \hat\beta_{\text{meta}}\big)^2$$
#
# where $k$ runs over cohorts, and Cochran's $Q$ (with $K - 1$ degrees of
# freedom) checks whether the cohorts disagree more than noise allows.

# %%
replicated_fit = per_feature_regression(ewas_design(replication), M_replication)
discovered = np.where(testing.bh_adjust(adjusted.p) < 0.05)[0]
same_direction = np.sign(adjusted.estimate.values[discovered]) == np.sign(replicated_fit.estimate.values[discovered])
replicated = (testing.bh_adjust(replicated_fit.p.values[discovered]) < 0.05) & same_direction
print(f"{len(discovered)} discovery hits; {replicated.sum()} replicate (FDR 5% and same direction); "
      f"{same_direction.sum()} agree in direction, sign test p = {testing.sign_test(same_direction.sum(), len(discovered)):.2g}")

weights = 1 / np.vstack([adjusted.se, replicated_fit.se]) ** 2
estimates = np.vstack([adjusted.estimate, replicated_fit.estimate])
meta_estimate = np.sum(weights * estimates, axis=0) / weights.sum(axis=0)
meta_se = 1 / np.sqrt(weights.sum(axis=0))
meta_p = 2 * stats.norm.sf(np.abs(meta_estimate / meta_se))
cochran_q = np.sum(weights * (estimates - meta_estimate) ** 2, axis=0)
meta_hits = testing.bh_adjust(meta_p) < 0.05
print(f"meta-analysis: {meta_hits.sum()} CpGs at FDR 5% ({np.sum(meta_hits & is_target)} true targets);  "
      f"Cochran's Q p < 0.05 at {np.mean(stats.chi2.sf(cochran_q, 1) < 0.05):.1%} of CpGs (about 5% expected)")

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(adjusted.estimate, replicated_fit.estimate, s=4, color=plots.PALETTE["light"], label="all CpGs")
ax.scatter(adjusted.estimate.values[discovered], replicated_fit.estimate.values[discovered], s=10,
           color=plots.PALETTE["red"], label="discovery hits")
ax.axhline(0, color="black", linewidth=0.6)
ax.axvline(0, color="black", linewidth=0.6)
ax.set_xlabel("CHIP effect, discovery cohort")
ax.set_ylabel("CHIP effect, replication cohort")
ax.set_title("Discovery hits keep their direction in the second cohort")
ax.legend(fontsize=8)
course.show(fig, "replication")

# %% [markdown]
# **What you see.** Nearly every discovery hit has the same sign in the
# replication cohort, and the sign test is overwhelming. Fewer pass FDR in the
# smaller cohort: replication [power](../../../docs/terms/power.md) is lower, and the discovery effects are
# inflated by selection (the winner's curse of Topic 43; Palmer and Pe'er 2017
# measured it in published GWAS). The meta-analysis finds more true targets
# than either cohort alone, and Cochran's Q flags about the expected 5% of
# CpGs, as it should when the cohorts share one true effect.
#
# Uddin et al. (2022) used the same two rules, FDR below 0.05 and the same
# direction. In their second cohort 66% of the CpGs found for any CHIP and 84%
# of those found for mutations in the gene DNMT3A replicated, but only 13% of
# those for TET2. They put the low number down to the few people with a TET2
# mutation in that cohort: a failed replication can be a lack of power.

# %% [markdown]
# ## 5. Enrichment: choose the background carefully
#
# Are CHIP hits enriched in enhancers? Suppose enhancer CpGs tend to sit at
# intermediate methylation levels. Our hits also favour intermediate levels,
# for a technical reason: those CpGs have room to move, so their effects are
# bigger and easier to detect. A Fisher test of "hit" against "enhancer" over
# all CpGs (Module 07) then reports enrichment even though CHIP targets were
# chosen with no regard to enhancers. The fix is a **matched background**:
# compare the hits with random sets of CpGs that have the same distribution of
# methylation level. (The eFORGE tool works this way: it compares the hits
# with 1,000 random probe sets matched on their position in genes and CpG
# islands; Breeze et al. 2016.) Split the CpGs into bins of mean level, and in
# each permutation draw, from each bin, as many random CpGs as there are hits
# in that bin (eq. (53.5)):
#
# $$p = \frac{1 + \#\{b : E_b \ge E_{\text{obs}}\}}{1 + B}$$
#
# where $E_{\text{obs}}$ is the number of hits in enhancers, $E_b$ the number
# for matched random set $b$, and $B$ the number of random sets.

# %%
# Saved in the course library as biostat/epigenome.py
def matched_enrichment(is_hit, in_annotation, matching_bins, n_sets, rng):
    """Enrichment of hits in an annotation against background sets matched on
    `matching_bins` (eq. (53.5)). Returns the observed count, the mean of the
    matched sets and the permutation p-value."""
    is_hit = np.asarray(is_hit, dtype=bool)
    observed = np.sum(is_hit & in_annotation)
    counts = np.zeros(n_sets)
    for b in range(n_sets):
        chosen = []
        for value in np.unique(matching_bins):
            pool = np.where(matching_bins == value)[0]
            chosen.append(rng.choice(pool, np.sum(is_hit[pool]), replace=False))
        counts[b] = np.sum(in_annotation[np.concatenate(chosen)])
    return observed, counts.mean(), (1 + np.sum(counts >= observed)) / (1 + n_sets)

# %%
in_enhancer = rng.random(n_cpgs) < np.where(room > 0.6, 0.5, 0.05)   # enhancers favour intermediate levels
hits = meta_hits
table = np.array([[np.sum(hits & in_enhancer), np.sum(hits & ~in_enhancer)],
                  [np.sum(~hits & in_enhancer), np.sum(~hits & ~in_enhancer)]])
naive_p = stats.fisher_exact(table).pvalue
level_bins = np.digitize(mean_level, np.quantile(mean_level, np.linspace(0, 1, 11)[1:-1]))
observed, matched_mean, matched_p = matched_enrichment(hits, in_enhancer, level_bins, 2000, rng)
print(f"hits in enhancers: {observed};  naive Fisher test p = {naive_p:.2g}")
print(f"matched background: {matched_mean:.1f} expected, permutation p = {matched_p:.3f}")

# %% [markdown]
# `np.digitize(mean_level, cuts)` puts each CpG in one of 10 bins of mean
# level. **What you see.** The naive test calls the enrichment significant;
# against a background matched on methylation level, the hits contain about as
# many enhancer CpGs as matched random sets do. The enrichment was a property
# of which CpGs are detectable, not of CHIP biology. The same logic lies
# behind GREAT for region sets (which accounts for how much of the genome each
# gene's regulatory domain covers, McLean et al. 2010) and the probe-number
# correction for gene sets in Module 23.

# %% [markdown]
# ## 6. Who counts as a carrier: clone size and misclassification
#
# CHIP is called from sequencing reads. A clone that makes up a fraction
# $f$ of the reads at a site (the **[variant allele fraction](../../../docs/terms/variant-allele-fraction.md)**, VAF) gives a
# number of mutant reads $A$ out of the $d$ reads covering the site (the
# **depth**) that follows a [binomial distribution](../../../docs/terms/binomial-distribution.md) (Module 04). A caller that
# needs at least $a$ mutant reads finds the clone with probability
# (eq. (53.6)):
#
# $$P(\text{called} \mid f, d) = P(A \ge a) = 1 - \sum_{k=0}^{a-1} \binom{d}{k} f^k (1-f)^{d-k}$$
#
# where $f$ is the VAF, $d$ the depth and $a$ the smallest number of mutant
# reads the caller accepts. At the 40x depth of whole-genome sequencing small
# clones are often missed, so some true carriers are counted as controls.
# (Kirmani et al. 2025 say that at this depth clones with a VAF above 10% are
# found reliably and smaller ones are not.) If a share $m$ of the people
# called controls are in fact carriers, the called controls have mean
# $(1-m)\mu_0 + m\,\mu_{\text{missed}}$, and the difference we estimate is
# (eq. (53.7)):
#
# $$\hat\Delta = \mu_{\text{called}} - \big[(1-m)\,\mu_0 + m\,\mu_{\text{missed}}\big] = (\mu_{\text{called}} - \mu_0) - m\,(\mu_{\text{missed}} - \mu_0)$$
#
# where $\mu_{\text{called}}$, $\mu_{\text{missed}}$ and $\mu_0$ are the mean
# methylation of called carriers, missed carriers and true non-carriers. The
# last term is the **misclassification** of carriers as controls, and it
# always pulls the estimate toward zero. A second force pushes the other way:
# a mutant clone changes methylation only in its own cells, so the shift in a
# blood sample grows with the clone's share of the cells, and the carriers we
# do call are the larger clones. Both CHIP papers therefore repeat the EWAS
# with a stricter definition (VAF above 10%) as a sensitivity analysis.

# %%
# Saved in the course library as biostat/epigenome.py
def detection_probability(vaf, depth, min_reads=3):
    """Chance that a clone with variant allele fraction `vaf` is called at
    sequencing `depth` when the caller needs `min_reads` mutant reads (eq. (53.6))."""
    return stats.binom.sf(min_reads - 1, depth, vaf)

# %%
vafs = np.linspace(0.005, 0.3, 200)
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
for depth, colour in [(40, "red"), (150, "blue"), (500, "green")]:
    axes[0].plot(vafs, detection_probability(vafs, depth), color=plots.PALETTE[colour], label=f"depth {depth}x")
axes[0].axvline(0.02, color="black", linestyle=":", linewidth=0.8)
axes[0].axvline(0.10, color="black", linestyle="--", linewidth=0.8)
axes[0].set_xlabel("variant allele fraction (VAF)")
axes[0].set_ylabel("chance the clone is called")
axes[0].set_title("Small clones are missed at low depth")
axes[0].legend(fontsize=8)
for f in (0.02, 0.05, 0.10):
    print(f"VAF {f:.0%}: called with probability {detection_probability(f, 40):.2f} at 40x, "
          f"{detection_probability(f, 150):.2f} at 150x")

# One CpG in 20,000 people. 15% carry a clone; its VAF is skewed toward small
# values. Methylation shifts in proportion to the share of mutant cells
# (2 x VAF for a heterozygous mutation), by 1.5 M-value units for a full clone.
n_people = 20000
carrier = rng.random(n_people) < 0.15
vaf = np.where(carrier, np.clip(rng.lognormal(np.log(0.06), 0.8, n_people), 0.005, 0.45), 0.0)
methylation = 1.5 * 2 * vaf + rng.normal(0, 0.5, n_people)
called = carrier & (stats.binom.rvs(40, np.maximum(vaf, 1e-9), random_state=rng) >= 3) & (vaf > 0.02)
large = called & (vaf > 0.10)
rows = []
for label, case, control in [("true carriers vs true non-carriers", carrier, ~carrier),
                             ("called carriers (VAF > 2%, 40x) vs called controls", called, ~called),
                             ("large clones (VAF > 10%) vs called controls", large, ~called)]:
    rows.append({"comparison": label, "cases": case.sum(),
                 "difference": methylation[case].mean() - methylation[control].mean()})
course.show_table(pd.DataFrame(rows), digits=3)
m = np.mean(carrier[~called])
mu_called, mu_missed = methylation[called].mean(), methylation[carrier & ~called].mean()
mu_0 = methylation[~carrier].mean()
print(f"means: called carriers {mu_called:.3f}, missed carriers {mu_missed:.3f}, non-carriers {mu_0:.3f};  m = {m:.3f}")
print(f"eq. (53.7): {(mu_called - mu_0) - m * (mu_missed - mu_0):.3f}  (the difference in the table: "
      f"{methylation[called].mean() - methylation[~called].mean():.3f})")

axes[1].hist(vaf[carrier], bins=60, color=plots.PALETTE["light"], label="all carriers")
axes[1].hist(vaf[called], bins=60, color=plots.PALETTE["blue"], label="called at 40x")
axes[1].set_xlabel("variant allele fraction")
axes[1].set_ylabel("people")
axes[1].set_title("Called carriers are the larger clones")
axes[1].legend(fontsize=8)
course.show(fig, "clone_detection")

# %% [markdown]
# `stats.binom.sf(a - 1, d, f)` is $P(A \ge a)$. **What you see.** At 40x a
# clone with VAF 2% is called about 5% of the time and one with VAF 10% about
# 80% of the time; at 150x even 5% clones are found almost always. In the
# simulated cohort fewer than half of the carriers are called, and the missed
# ones sit among the controls (about 8% of the called controls). Eq. (53.7)
# reproduces the estimated difference exactly: the missed carriers subtract
# $m(\mu_{\text{missed}} - \mu_0)$, a small amount because their clones are
# small. The estimate is still larger than the difference between all true
# carriers and non-carriers, because calling keeps the large clones, and the
# stricter VAF > 10% comparison is larger again. A stronger effect under the
# stricter definition is what this model predicts, so it supports, rather than
# contradicts, the main analysis; the estimate always describes the carriers
# that sequencing can see. In real data the two analyses were similar: Kirmani
# et al. (2025) found 78% of their CpGs again with the stricter definition.

# %% [markdown]
# ## 7. Pooling cohorts: genomic control and shared participants
#
# Two checks come before a meta-analysis. First, a cohort whose z-values are
# inflated by [bias](../../../docs/terms/bias.md) would get too much weight. Kirmani et al. (2025) corrected
# such cohorts before pooling. The usual correction uses the cohort's own
# $\lambda$ (eq. (53.8)):
#
# $$z_{\text{GC}} = \frac{z}{\sqrt{\lambda}}, \qquad \text{SE}_{\text{GC}} = \text{SE}\,\sqrt{\lambda}$$
#
# which divides each $z^2$ by $\lambda$ and lowers that cohort's weight
# $w = 1/\text{SE}^2$ by the factor $\lambda$. Section 3 showed the cost: if
# the inflation is real signal, the correction removes signal too, which is
# why that paper applied a correction only above a high value,
# $\lambda > 1.5$.
#
# Second, the meta-analysis formula (eq. (53.4)) assumes the cohorts are
# **independent**. Cohorts sometimes share participants: in Kirmani et al.
# (2025) some people were in two of the four cohorts and were kept in both.
# Then the two estimates are correlated, with correlation close to
# $\rho = n_s / \sqrt{n_1 n_2}$ under the null, where $n_s$ is the number of
# [shared people](../../../docs/terms/sample-overlap.md) and $n_1, n_2$ the cohort sizes (Lin and Sullivan 2009). The
# [variance](../../../docs/terms/variance.md) of the pooled estimate is then (eq. (53.9)):
#
# $$\operatorname{Var}(\hat\beta_{\text{meta}}) = \frac{w_1^2 v_1 + w_2^2 v_2 + 2\,w_1 w_2\,\rho\,\sqrt{v_1 v_2}}{(w_1 + w_2)^2}$$
#
# where $v_k = \text{SE}_k^2$ and $w_k = 1/v_k$. The usual formula drops the
# last term, so with shared people it reports a [standard error](../../../docs/terms/standard-error.md) that is too
# small and too many hits. $\rho$ can also be estimated from the data, as the
# correlation of the two cohorts' z-values over CpGs with no effect.

# %%
# Saved in the course library as biostat/epigenome.py
def overlap_meta(estimates, ses, rho):
    """Fixed-effect meta-analysis of two correlated estimates (eq. (53.9)).
    Returns the pooled estimate and its standard error."""
    e1, e2 = estimates
    v1, v2 = np.asarray(ses[0]) ** 2, np.asarray(ses[1]) ** 2
    w1, w2 = 1 / v1, 1 / v2
    estimate = (w1 * e1 + w2 * e2) / (w1 + w2)
    variance = (w1 ** 2 * v1 + w2 ** 2 * v2 + 2 * w1 * w2 * rho * np.sqrt(v1 * v2)) / (w1 + w2) ** 2
    return estimate, np.sqrt(variance)

# %%
# 2,000 null CpGs measured in 1,600 people. Cohort A is people 0-999, cohort B
# people 600-1,599, so 400 people are in both.
n_null, pool = 2000, 1600
exposure = (rng.random(pool) < 0.3).astype(float)
M_null = rng.normal(0, 1, (n_null, pool))
in_a, in_b = np.arange(pool) < 1000, np.arange(pool) >= 600
design_a = np.column_stack([np.ones(in_a.sum()), exposure[in_a]])
design_b = np.column_stack([np.ones(in_b.sum()), exposure[in_b]])
fit_a = per_feature_regression(design_a, M_null[:, in_a])
fit_b = per_feature_regression(design_b, M_null[:, in_b])
rho_formula = 400 / np.sqrt(1000 * 1000)
rho_data = np.corrcoef(fit_a.t, fit_b.t)[0, 1]
rows = []
for label, rho in [("ignore the overlap (rho = 0)", 0.0), ("rho from n_s / sqrt(n1 n2)", rho_formula),
                   ("rho from the null z-values", rho_data)]:
    estimate, se = overlap_meta((fit_a.estimate.values, fit_b.estimate.values),
                                (fit_a.se.values, fit_b.se.values), rho)
    p = 2 * stats.norm.sf(np.abs(estimate / se))
    rows.append({"analysis": label, "rho": rho, "share of null CpGs with p < 0.05": np.mean(p < 0.05)})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# **What you see.** Every CpG here is null, so 5% of them should reach
# $p < 0.05$. Ignoring the 400 shared people gives too many, because the
# pooled standard error is too small. Using $\rho$ in eq. (53.9), from the
# formula or from the correlation of the null z-values (both about 0.4),
# brings the rate back to about 5%. When cohorts may overlap, find out how
# many people they share, or estimate $\rho$ from the null CpGs.

# %% [markdown]
# ## 8. Comparing two EWAS, and linking CpGs to expression
#
# **Do two exposures change the same CpGs?** Uddin et al. (2022) compared
# their CHIP EWAS with an EWAS of age by the [correlation](../../../docs/terms/correlation.md) of the two sets of
# z-values across all CpGs, and found none (-0.015). Among the CpGs that were
# hits for CHIP it was 0.44, so say which CpGs a correlation was computed on.
# A z-value is the effect divided by its standard error, and the standard
# error depends on the sample size, so the correlation of z measures how
# similar the two patterns of effects are, but only if nothing links the two
# analyses. Two things can create a correlation on their own: shared people
# (section 7) and a shared [confounder](../../../docs/terms/confounder.md). CHIP becomes more common with age, so a
# CHIP model without age picks up the age pattern.
#
# **From a CpG to a gene.** An expression quantitative trait methylation
# (**eQTM**) analysis regresses the expression of a nearby gene on the CpG's
# methylation, adjusting for covariates. Kirmani et al. (2025) first removed
# the covariates from both and then regressed residual on residual. The
# [Frisch-Waugh-Lovell theorem](../../../docs/terms/frisch-waugh-lovell-theorem.md) says this gives exactly the same slope as the
# full model (eq. (53.10)):
#
# $$\hat b = \frac{\tilde{\mathbf m}^\top \tilde{\mathbf e}}{\tilde{\mathbf m}^\top \tilde{\mathbf m}}, \qquad \tilde{\mathbf m} = (\mathbf I - \mathbf H_C)\,\mathbf m, \quad \tilde{\mathbf e} = (\mathbf I - \mathbf H_C)\,\mathbf e$$
#
# where $\mathbf m$ is the methylation of one CpG across people, $\mathbf e$
# the gene's expression, $\mathbf C$ the covariate matrix and
# $\mathbf H_C = \mathbf C(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$ the
# matrix that fits the covariates (Module 16). The slope is the same; the
# standard error from the residual regression uses $n - 2$ degrees of
# freedom instead of $n - p - 1$ (with $p$ the number of covariates), so it
# is slightly too small unless corrected.

# %%
age_fit = per_feature_regression(ewas_design(discovery)[:, [0, 2, 1, 3, 4, 5, 6, 7]], M_discovery)   # age is now column 1
chip_no_age = per_feature_regression(np.delete(ewas_design(discovery), [2, 3], axis=1), M_discovery)
print(f"correlation of z-values, CHIP EWAS vs age EWAS: CHIP model with age {np.corrcoef(adjusted.t, age_fit.t)[0, 1]:.2f}, "
      f"CHIP model without age {np.corrcoef(chip_no_age.t, age_fit.t)[0, 1]:.2f}")

cpg = chip_targets[0]
covariate_matrix = np.delete(ewas_design(discovery), 1, axis=1)          # intercept, age, age^2, sex, batch, neutrophils
expression = 2.0 - 0.8 * M_discovery[cpg] + 1.5 * discovery.neutrophils + 0.01 * discovery.age + rng.normal(0, 0.5, len(discovery))
full = np.linalg.lstsq(np.column_stack([covariate_matrix, M_discovery[cpg]]), expression, rcond=None)[0][-1]
fit_covariates = covariate_matrix @ np.linalg.pinv(covariate_matrix)
m_resid = M_discovery[cpg] - fit_covariates @ M_discovery[cpg]
e_resid = expression - fit_covariates @ expression
print(f"eQTM slope: full model {full:.4f};  residual on residual {m_resid @ e_resid / (m_resid @ m_resid):.4f}  (truth -0.8)")

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].scatter(age_fit.t, chip_no_age.t, s=4, color=plots.PALETTE["red"], label="CHIP model without age")
axes[0].scatter(age_fit.t, adjusted.t, s=4, color=plots.PALETTE["blue"], label="CHIP model with age")
axes[0].set_xlabel("z-value, age EWAS")
axes[0].set_ylabel("z-value, CHIP EWAS")
axes[0].set_title("A shared confounder makes signatures look alike")
axes[0].legend(fontsize=8)
axes[1].scatter(m_resid, e_resid, s=8, color=plots.PALETTE["blue"])
axes[1].set_xlabel("methylation, covariates removed")
axes[1].set_ylabel("expression, covariates removed")
axes[1].set_title("eQTM on residuals: same slope as the full model")
course.show(fig, "signatures_and_eqtm")

# %% [markdown]
# `np.linalg.pinv(C)` gives $(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$,
# so `C @ pinv(C)` is the matrix $\mathbf H_C$ that fits the covariates.
# **What you see.** In this simulation the CHIP and age effects were drawn
# independently, so the honest correlation of the two signatures is near
# zero, and that is what the CHIP model with age gives. Drop age from the
# CHIP model and the two signatures appear related, only because carriers
# are older. On the right, the residual-on-residual slope equals the
# full-model slope to every printed digit (eq. (53.10)), and both are close
# to the true $-0.8$.

# %% [markdown]
# ## What to take away
#
# 1. An EWAS is one linear model per CpG with the same design; adjust for
#    age, sex, batch and cell mix, which can confound the exposure.
# 2. $\lambda > 1$ in an EWAS can be bias or real signal, and no correction
#    can tell which; remove bias by design and use corrections with care.
# 3. Replicate by FDR and direction (sign test), then meta-analyse with
#    inverse-variance weights and check heterogeneity with Q.
# 4. Test enrichment against a background matched on whatever makes a CpG
#    detectable (methylation level, probe density, CpG content).
# 5. Small clones are missed at low sequencing depth; missed carriers sit
#    among the controls and pull the effect toward zero (eq. (53.7)). The
#    estimate describes the clones sequencing can see, which are the large ones.
# 6. Before pooling cohorts, check for inflation and for shared people;
#    shared people need the correlation term of eq. (53.9).
# 7. A correlation between two EWAS signatures can come from a shared
#    confounder; residual-on-residual regression gives the full-model slope.
#
# ## Sources
#
# - Breeze CE, et al. (2016). eFORGE: a tool for identifying cell type-specific signal in epigenomic data. *Cell Reports* 17(8):2137-2150. [doi](https://doi.org/10.1016/j.celrep.2016.10.059)
# - Devlin B, Roeder K (1999). Genomic control for association studies. *Biometrics* 55(4):997-1004. [doi](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
# - Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
# - Jaiswal S, et al. (2014). Age-related clonal hematopoiesis associated with adverse outcomes. *New England Journal of Medicine* 371(26):2488-2498. [doi](https://doi.org/10.1056/NEJMoa1408617)
# - Kirmani S, et al. (2025). Epigenome-wide DNA methylation association study of CHIP provides insight into perturbed gene regulation. *Nature Communications* 16:4678. [doi](https://doi.org/10.1038/s41467-025-59333-w)
# - Lin DY, Sullivan PF (2009). Meta-analysis of genome-wide association studies with overlapping subjects. *American Journal of Human Genetics* 85(6):862-872. [doi](https://doi.org/10.1016/j.ajhg.2009.11.001)
# - McLean CY, et al. (2010). GREAT improves functional interpretation of cis-regulatory regions. *Nature Biotechnology* 28(5):495-501. [doi](https://doi.org/10.1038/nbt.1630)
# - Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)
# - Uddin MDM, et al. (2022). Clonal hematopoiesis of indeterminate potential, DNA methylation, and risk for coronary artery disease. *Nature Communications* 13:5350. [doi](https://doi.org/10.1038/s41467-022-33093-3)
# - van Iterson M, van Zwet EW, Heijmans BT (2017). Controlling bias and inflation in epigenome- and transcriptome-wide association studies using the empirical null distribution. *Genome Biology* 18:19. [doi](https://doi.org/10.1186/s13059-016-1131-9)
#
# **Next:** [Applied 28b Survival analysis with molecular biomarkers](28b_survival_biomarkers.ipynb).
