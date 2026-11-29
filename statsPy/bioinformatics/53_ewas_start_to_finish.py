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
# **Curriculum link:** `stats.md` -> Topic 53, equations (53.1)-(53.5)
# ([Topic 53](../../../stats.md#topic-53-an-epigenome-wide-association-study-start-to-finish))
# **Assumes:** `08`, `11`, `23`, `24`, `38`, `47`.
# **Reading order:** step 53 of 70, about 60 minutes.
#
# **Next:** [Module 54 Aging clocks and mortality scores](54_aging_clocks.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 23 covered the units of methylation data (beta and M values) and
# cell-type adjustment. Module 24 covered genomic inflation in [GWAS](../../../glossary.md#gwas), Module 38
# [meta-analysis](../../../glossary.md#meta-analysis), and Module 47 the [sign test](../../../glossary.md#sign-test). Papers on clonal
# haematopoiesis (CHIP) and methylation chain all of these together: one
# regression per [CpG](../../../glossary.md#cpg), a check of inflation, replication in a second cohort,
# a meta-analysis, and an [enrichment](../../../glossary.md#gene-set-and-enrichment) test. This module runs that chain once,
# on simulated data where we know the truth, and stops at the two places
# where it most often goes wrong: correcting inflation that is real signal,
# and testing enrichment against the wrong background.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | one [linear model](../../../glossary.md#linear-regression) per CpG, all at once with matrices, eq. (53.1) | `np.linalg.lstsq` on a whole matrix |
# | genomic inflation $\lambda$, and why it overcorrects in an [EWAS](../../../glossary.md#ewas), eq. (53.2) | |
# | an empirical null from the centre of the z-values, eq. (53.3) | |
# | replication by [FDR](../../../glossary.md#false-discovery-rate) and direction; inverse-variance meta-analysis, eq. (53.4) | |
# | enrichment against a matched background, eq. (53.5) | [permutation](../../../glossary.md#permutation-test) within bins |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "stats.md").exists() and course_root != course_root.parent:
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
# (blood cell mix), and CHIP status (about 15% carry it, more often when
# older). Methylation, on the [M-value](../../../glossary.md#beta-value-and-m-value) scale, depends on age at many CpGs, on
# neutrophil fraction at many CpGs, and on CHIP at 150 CpGs (5%). CHIP also
# raises the neutrophil fraction, so cell mix is a [confounder](../../../glossary.md#confounder) (Topic 23).
# Real CpGs also differ in their mean level; at intermediate levels (near
# 50% methylated) a CpG has more room to move, and we let effects be larger
# there.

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
# CHIP effect we test, and $\mathbf c_i$ the [covariates](../../../glossary.md#covariate) (age, age$^2$, sex,
# batch, neutrophils). The [design matrix](../../../glossary.md#design-matrix) is the same for every CpG, so all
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
# `np.linalg.lstsq(X, Y.T)` solves all 3,000 [least-squares](../../../glossary.md#least-squares) problems at once,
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
# median of a $\chi^2_1$ variable. In a GWAS most [SNPs](../../../glossary.md#snp) have no effect, so
# $\lambda > 1$ signals [bias](../../../glossary.md#bias). In an EWAS of age, smoking or CHIP, *many* CpGs
# truly change, which also pushes the median up. Dividing every $z^2$ by
# $\lambda$ (genomic control) then removes real signal.
#
# A gentler tool estimates the null from the **centre** of the z-values,
# where null CpGs should dominate (Efron's empirical null). Take the middle
# half of the z-values, estimate their centre $\mu_0$ and spread
# $\sigma_0$, and rescale (eq. (53.3)):
#
# $$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}$$
#
# Tools such as `bacon` do a more careful version of this. The question is
# whether a correction helps, and the answer depends on *why* the z-values
# are inflated. We compare two situations with $\lambda$ above 1: **bias**
# (the model without cell adjustment) and **real widespread signal** (we add
# a small true CHIP effect to 40% of CpGs, a pattern seen for age and
# smoking).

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
# replication cohort, and the sign test is overwhelming. Fewer pass FDR in
# the smaller cohort: replication [power](../../../glossary.md#power) is lower, and the discovery effects
# are inflated by selection (the winner's curse of Topic 43). The
# meta-analysis finds more true targets than either cohort alone, and
# Cochran's Q flags about the expected 5% of CpGs, as it should when the
# cohorts share one true effect.

# %% [markdown]
# ## 5. Enrichment: choose the background carefully
#
# Are CHIP hits enriched in enhancers? Suppose enhancer CpGs tend to sit at
# intermediate methylation levels. Our hits also favour intermediate levels,
# for a technical reason: those CpGs have room to move, so their effects are
# bigger and easier to detect. A Fisher test of "hit" against "enhancer"
# over all CpGs (Module 07) then reports enrichment even though CHIP targets
# were chosen with no regard to enhancers. The fix is a **matched
# background**: compare the hits with random sets of CpGs that have the
# same distribution of methylation level (eFORGE and similar tools match on
# probe properties in this way). Split the CpGs into bins of mean level,
# and in each permutation draw, from each bin, as many random CpGs as there
# are hits in that bin (eq. (53.5)):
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
# against a background matched on methylation level, the hits contain about
# as many enhancer CpGs as matched random sets do. The enrichment was a
# property of which CpGs are detectable, not of CHIP biology. The same logic
# lies behind GREAT for region sets (which accounts for how much of the
# genome each gene's regulatory domain covers) and the probe-number
# correction for gene sets in Module 23.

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
#
# **Next:** [Module 54 Aging clocks and mortality scores](54_aging_clocks.ipynb).
