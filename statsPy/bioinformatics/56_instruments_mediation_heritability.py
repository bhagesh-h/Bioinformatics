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
# # Module 56: Instruments, mediation and heritability
#
# **Curriculum link:** Topic 56, equations (56.1)-(56.6)
# ([Topic 56](../../../docs/topics/topic-56-instruments-mediation-and-heritability.md))
# **Assumes:** `05`, `10`, `14`, `32`, `43`.
# **Reading order:** step 70 of 74, about 60 minutes.
#
# **Next:** [Module 44 Power and design for omics](44_power_and_design_for_omics.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 43 estimated causal effects with [Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md) (MR) from
# many genetic variants, and [heritability](../../../docs/terms/heritability.md) from [GWAS](../../../docs/terms/gwas.md) summary statistics.
# Methylation papers use three more tools that were missing. Uddin et al.
# (2022) and Kirmani et al. (2025) asked whether methylation changes linked to
# clonal haematopoiesis (CHIP) cause heart disease. Both used instruments, and
# Uddin et al. also tested mediation:
#
# - **checks on the genetic instruments**: the [Wald ratio](../../../docs/terms/wald-ratio.md) for one variant,
#   instrument strength, removing outlying variants, and the direction of the
#   effect;
# - **testing an indirect (mediated) effect**, for example "age changes
#   methylation partly through clonal haematopoiesis", with the [Sobel test](../../../docs/terms/sobel-test.md)
#   and the [bootstrap](../../../docs/terms/bootstrap.md);
# - **heritability from families**, the older route, with a kinship matrix. Lu
#   et al. (2019) used it to show that [age acceleration](../../../docs/terms/age-acceleration.md) by GrimAge is partly
#   inherited ($h^2 = 0.30$).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the Wald ratio and its [standard error](../../../docs/terms/standard-error.md), eq. (56.1) | |
# | instrument strength: the first-stage F statistic, eq. (56.2) | |
# | removing outlying instruments; the Steiger direction test, eqs. (56.3)-(56.4) | |
# | the Sobel test versus a bootstrap interval for an indirect effect, eq. (56.5) | |
# | heritability from families with a kinship matrix, eq. (56.6) | a multivariate normal [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) per family |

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
from scipy import optimize, stats        # scipy: optimisation and distributions
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots        # course library

course.setup("56_instruments_mediation_heritability")
rng = np.random.default_rng(56)

# %% [markdown]
# ## 1. One variant: the Wald ratio
#
# A genetic variant $G$ raises methylation at a [CpG](../../../docs/terms/cpg.md) ($X$) by $\beta_X$ per
# [allele](../../../docs/terms/allele.md), and (only through $X$) changes a disease marker $Y$ by
# $\beta_Y = \theta\beta_X$, where $\theta$ is the causal effect of $X$ on
# $Y$. The **Wald ratio** estimates $\theta$ from the two regressions on $G$
# (eq. (56.1)):
#
# $$\hat\theta = \frac{\hat\beta_Y}{\hat\beta_X}, \qquad \text{SE}(\hat\theta) \approx \sqrt{\frac{\text{SE}_Y^2}{\hat\beta_X^2} + \frac{\hat\beta_Y^2\,\text{SE}_X^2}{\hat\beta_X^4}}$$
#
# where $\text{SE}_X$ and $\text{SE}_Y$ are the standard errors of the two
# regression slopes; the SE comes from the delta method (Module 05). The first
# term is often used alone; the second matters when $\hat\beta_X$ is
# imprecise. A hidden [confounder](../../../docs/terms/confounder.md) $U$ affects both $X$ and $Y$; the ordinary
# regression of $Y$ on $X$ is [biased](../../../docs/terms/bias.md) by it, but $G$ is not related to $U$:
# people get their alleles at random from their parents (Lawlor et al. 2008).
# Kirmani et al. (2025) used the Wald ratio for every CpG that had only one
# usable variant.

# %%
def simulate_mr(n, instrument_strength, theta, rng):
    """One-sample MR data: G (0/1/2 alleles), confounder U, exposure X, outcome Y."""
    g = rng.binomial(2, 0.3, n)
    u = rng.normal(0, 1, n)
    x = instrument_strength * g + u + rng.normal(0, 1, n)
    y = theta * x + 1.5 * u + rng.normal(0, 1, n)
    return g, x, y


def slope_and_se(x, y):
    """Least-squares slope of y on x and its SE (Module 11)."""
    fit = models.LinearModel(np.column_stack([np.ones(len(x)), x]), y, ["intercept", "slope"])
    return fit.coef[1], fit.se[1]


g, x, y = simulate_mr(20000, 0.5, 0.3, rng)
beta_x, se_x = slope_and_se(g, x)
beta_y, se_y = slope_and_se(g, y)
wald = beta_y / beta_x
wald_se = np.sqrt(se_y ** 2 / beta_x ** 2 + beta_y ** 2 * se_x ** 2 / beta_x ** 4)
naive, naive_se = slope_and_se(x, y)
print(f"true effect 0.30;  ordinary regression of Y on X: {naive:.3f} (confounded)")
print(f"Wald ratio: {wald:.3f} (SE {wald_se:.3f}, first term only {se_y / abs(beta_x):.3f})")

# %% [markdown]
# **What you see.** The ordinary regression is pulled far from 0.3 by the
# confounder; the Wald ratio is close to it, with a wider standard error.

# %% [markdown]
# ## 2. Weak instruments
#
# If the variant barely moves $X$, the ratio divides by a number close to 0
# and becomes unstable; in one-sample MR it is also biased **toward the
# confounded regression** (Burgess and Thompson 2011). When the two slopes
# come from two separate samples, the bias is toward zero instead (Burgess et
# al. 2016). Instrument strength is measured by the **first-stage F
# statistic** (eq. (56.2)):
#
# $$F = \frac{\hat\beta_X^2}{\text{SE}_X^2}$$
#
# for one variant (the squared t-statistic of $G$ in the regression of $X$ on
# $G$). The usual rule asks for $F > 10$. In one-sample data, $F = 10$ means
# that about 10% of the confounding bias is left (Burgess et al. 2016), so 10
# is a minimum, not a guarantee. We repeat the study 500 times at three
# strengths.

# %%
rows = []
for strength in (0.03, 0.08, 0.5):
    ratios, f_values = [], []
    for _ in range(500):
        g_s, x_s, y_s = simulate_mr(2000, strength, 0.3, rng)
        bx, sx = slope_and_se(g_s, x_s)
        by, _ = slope_and_se(g_s, y_s)
        ratios.append(by / bx)
        f_values.append((bx / sx) ** 2)
    rows.append({"instrument strength": strength, "median F": np.median(f_values),
                 "median Wald ratio": np.median(ratios), "IQR of ratios": np.subtract(*np.percentile(ratios, [75, 25]))})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# `np.subtract(*np.percentile(r, [75, 25]))` is the [interquartile range](../../../docs/terms/range-and-interquartile-range.md).
# **What you see.** With a strong instrument ($F$ in the hundreds) the ratio
# sits near 0.3 with a small spread. With weak ones ($F$ below 10) the ratios
# scatter wildly and their middle drifts toward the confounded value. Report
# $F$ for every instrument.

# %% [markdown]
# ## 3. Many variants: outliers and direction
#
# With several independent variants, each gives its own Wald ratio $r_j$, and
# the inverse-variance weighted (IVW) average of Module 43 combines them
# (Burgess et al. 2013). A variant that also affects $Y$ by another route
# (pleiotropy) gives a ratio far from the rest. The **HEIDI-outlier** step of
# the GSMR method removes such variants, those with $P < 0.01$ in a test
# against the rest (Zhu et al. 2018); a simple version tests each ratio
# against the IVW estimate (eq. (56.3)):
#
# $$z_j = \frac{r_j - \hat\theta_{\text{IVW}}}{\text{SE}(r_j)}$$
#
# where $\text{SE}(r_j)$ is the Wald-ratio SE of variant $j$; variants with
# $|z_j|$ above 3 are dropped and the estimate recomputed.
#
# Is the effect really from $X$ to $Y$, and not the reverse? The **Steiger
# test** (Hemani et al. 2017) compares how much [variance](../../../docs/terms/variance.md) the variants explain
# in each (eq. (56.4)):
#
# $$z_{\text{Steiger}} = \frac{\operatorname{atanh}(r_{GX}) - \operatorname{atanh}(r_{GY})}{\sqrt{1/(n_X - 3) + 1/(n_Y - 3)}}$$
#
# where $r_{GX}$ and $r_{GY}$ are the [correlations](../../../docs/terms/correlation.md) of the variant score with
# $X$ and $Y$ and $n$ the sample sizes (the Fisher $z$ of Module 10). If $X$
# causes $Y$, the variants should explain more of $X$ than of $Y$
# ($z_{\text{Steiger}} > 0$). The test can point the wrong way when one of the
# two traits is measured with much more error than the other, or when variants
# are pleiotropic (Hemani et al. 2017).

# %%
n = 20000
n_variants = 12
genotypes = rng.binomial(2, 0.3, (n, n_variants))
effects_on_x = rng.uniform(0.15, 0.3, n_variants)
pleiotropy = np.zeros(n_variants)
pleiotropy[[3, 8]] = [0.25, -0.2]                     # two variants also act on Y directly
u = rng.normal(0, 1, n)
x = genotypes @ effects_on_x + u + rng.normal(0, 1, n)
y = 0.3 * x + genotypes @ pleiotropy + 1.5 * u + rng.normal(0, 1, n)
summary = pd.DataFrame([dict(zip(["bx", "sx"], slope_and_se(genotypes[:, j], x))) | dict(zip(["by", "sy"], slope_and_se(genotypes[:, j], y)))
                        for j in range(n_variants)])
summary["ratio"] = summary.by / summary.bx
summary["ratio_se"] = summary.sy / summary.bx.abs()


def ivw(table):
    w = 1 / table.ratio_se ** 2
    return np.sum(w * table.ratio) / np.sum(w), 1 / np.sqrt(np.sum(w))


all_ivw, all_se = ivw(summary)
summary["z"] = (summary.ratio - all_ivw) / summary.ratio_se
kept = summary[np.abs(summary.z) < 3.0]
clean_ivw, clean_se = ivw(kept)
print(f"IVW with all 12 variants: {all_ivw:.3f} (SE {all_se:.3f});  after removing |z| >= 3 "
      f"({n_variants - len(kept)} removed: variants {list(summary.index[np.abs(summary.z) >= 3])}): {clean_ivw:.3f} (SE {clean_se:.3f})")
score = genotypes[:, kept.index] @ kept.bx.values
r_gx, r_gy = np.corrcoef(score, x)[0, 1], np.corrcoef(score, y)[0, 1]
steiger = (np.arctanh(r_gx) - np.arctanh(abs(r_gy))) / np.sqrt(2 / (n - 3))
print(f"Steiger: r(G,X) = {r_gx:.3f}, r(G,Y) = {r_gy:.3f}, z = {steiger:.1f}  (positive: X -> Y is the right direction)")

fig, ax = plt.subplots(figsize=(6.5, 4))
ax.errorbar(summary.bx, summary.by, xerr=1.96 * summary.sx, yerr=1.96 * summary.sy, fmt="o",
            color=plots.PALETTE["blue"], ecolor=plots.PALETTE["light"])
outliers = summary[np.abs(summary.z) >= 3]
ax.scatter(outliers.bx, outliers.by, s=80, facecolors="none", edgecolors=plots.PALETTE["red"], label="removed as outliers")
grid = np.array([0, summary.bx.max() * 1.1])
ax.plot(grid, all_ivw * grid, color=plots.PALETTE["orange"], linestyle="--", label=f"IVW, all ({all_ivw:.2f})")
ax.plot(grid, clean_ivw * grid, color=plots.PALETTE["green"], label=f"IVW, outliers removed ({clean_ivw:.2f})")
ax.set_xlabel("effect of variant on X (methylation)")
ax.set_ylabel("effect of variant on Y")
ax.set_title("Each variant is a point; the causal effect is the slope")
ax.legend(fontsize=8)
course.show(fig, "mr_outliers")

# %% [markdown]
# **What you see.** Each variant's effects on $X$ and $Y$ fall near a line
# through the origin whose slope is the causal effect. The two pleiotropic
# variants sit off the line; removing them brings the IVW estimate back near
# the true 0.3. The Steiger $z$ is large and positive: the variants explain
# far more of $X$ than of $Y$, as they should if $X$ causes $Y$.

# %% [markdown]
# ## 4. Mediation: the Sobel test and the bootstrap
#
# Does age change methylation partly *through* CHIP? With exposure $A$
# (age), [mediator](../../../docs/terms/mediator.md) $M$ (CHIP) and outcome $Y$ (methylation), fit
# $M = a A + \dots$ and $Y = b M + c' A + \dots$. The indirect effect is
# $ab$ (Module 32). The **Sobel test** treats $ab$ as approximately normal
# (eq. (56.5)):
#
# $$z = \frac{\hat a\hat b}{\sqrt{\hat b^2\,\text{SE}_a^2 + \hat a^2\,\text{SE}_b^2}}$$
#
# where $\text{SE}_a$ and $\text{SE}_b$ are the SEs of the two coefficients. A
# product of two normal estimates is not normal except in special cases
# (MacKinnon et al. 2004). Here it is [skewed](../../../docs/terms/skewness.md), so the Sobel test is
# conservative in small samples (our simulation below shows the shape); the
# bootstrap (refit both models on resampled people, take the 2.5% and 97.5%
# points of $\hat a\hat b$) does not need normality (Preacher and Hayes 2004),
# and resampling gave more accurate intervals in simulations (MacKinnon et al.
# 2004). We compare them in a study of 200 people.

# %%
def indirect_effect(a_data, m_data, y_data):
    """Coefficients a (A -> M) and b (M -> Y given A), with their SEs."""
    first = models.LinearModel(np.column_stack([np.ones(len(a_data)), a_data]), m_data, ["intercept", "a"])
    second = models.LinearModel(np.column_stack([np.ones(len(a_data)), m_data, a_data]), y_data, ["intercept", "b", "c"])
    return first.coef[1], first.se[1], second.coef[1], second.se[1]


n_small = 200
exposure = rng.normal(0, 1, n_small)
mediator = 0.35 * exposure + rng.normal(0, 1, n_small)
outcome = 0.35 * mediator + 0.2 * exposure + rng.normal(0, 1, n_small)
a, se_a, b, se_b = indirect_effect(exposure, mediator, outcome)
sobel_z = a * b / np.sqrt(b ** 2 * se_a ** 2 + a ** 2 * se_b ** 2)
boot = []
for _ in range(2000):
    rows = rng.integers(0, n_small, n_small)
    a_b, _, b_b, _ = indirect_effect(exposure[rows], mediator[rows], outcome[rows])
    boot.append(a_b * b_b)
low, high = np.percentile(boot, [2.5, 97.5])
print(f"indirect effect ab = {a * b:.3f};  Sobel z = {sobel_z:.2f}, p = {2 * stats.norm.sf(abs(sobel_z)):.3f}")
print(f"bootstrap 95% interval for ab: {low:.3f} to {high:.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.hist(boot, bins=50, color=plots.PALETTE["light"], density=True, label="bootstrap ab")
grid = np.linspace(min(boot), max(boot), 200)
sobel_se = abs(a * b / sobel_z)
ax.plot(grid, stats.norm.pdf(grid, a * b, sobel_se), color=plots.PALETTE["red"], label="normal curve assumed by Sobel")
ax.axvline(0, color="black", linewidth=0.8)
ax.set_xlabel("indirect effect a x b")
ax.set_title("The product ab is skewed; Sobel assumes it is normal")
ax.legend(fontsize=8)
course.show(fig, "sobel")

# %% [markdown]
# **What you see.** The bootstrap distribution of $ab$ is skewed to the right,
# and the Sobel normal curve does not fit it well. The bootstrap interval is
# the one to report.
#
# A real answer can be "no". Uddin et al. (2022) ran a Sobel test at 4,341
# CpGs that change with age, with CHIP as the mediator. Only 174 had
# $p < 0.05$, fewer than chance alone would give, and none passed an [FDR](../../../docs/terms/false-discovery-rate.md) of
# 5%. One caution no test can fix: with cross-sectional data, "age causes CHIP
# causes methylation" and other orderings can fit the same correlations; the
# order must come from biology or from the timing of measurements, not from
# the model. Maxwell and Cole (2007) show that cross-sectional estimates of
# mediation can be far from the effects that unfold over time.

# %% [markdown]
# ## 5. Heritability from families
#
# Relatives share genes in known proportions: a parent and child, or two
# full siblings, share half their genome on average. The **kinship matrix**
# $\boldsymbol\Phi$ records this (kinship 0.25 for these pairs, 0.5 on the
# diagonal), and a variance-components model splits a trait's variance into a
# genetic and an environmental part (eq. (56.6)):
#
# $$\mathbf y = \mathbf X\boldsymbol\beta + \mathbf g + \mathbf e, \qquad \operatorname{Cov}(\mathbf g) = 2\boldsymbol\Phi\,\sigma_g^2, \qquad \operatorname{Cov}(\mathbf e) = \mathbf I\sigma_e^2, \qquad h^2 = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_e^2}$$
#
# where $\mathbf g$ is the genetic value, $\mathbf e$ the environment and
# noise, and $h^2$ the (narrow-sense) heritability. Families are independent
# of each other, so the likelihood is a product of one multivariate normal
# per family. We simulate 400 families (two unrelated parents, two children)
# with $h^2 = 0.4$ and fit $\sigma_g^2$, $\sigma_e^2$ by maximum likelihood.

# %%
relationship = 2 * np.array([[0.5, 0.0, 0.25, 0.25],          # 2 Phi for mother, father, child 1, child 2
                             [0.0, 0.5, 0.25, 0.25],
                             [0.25, 0.25, 0.5, 0.25],
                             [0.25, 0.25, 0.25, 0.5]])
n_families, true_h2 = 400, 0.4
genetic = rng.multivariate_normal(np.zeros(4), true_h2 * relationship, n_families)
trait = 10 + genetic + rng.normal(0, np.sqrt(1 - true_h2), (n_families, 4))


def family_negative_loglik(log_variances, trait, relationship):
    """Negative log-likelihood of the variance-components model (eq. (56.6)), mean profiled out."""
    sigma_g2, sigma_e2 = np.exp(log_variances)
    covariance = sigma_g2 * relationship + sigma_e2 * np.eye(relationship.shape[0])
    centred = trait - trait.mean()
    return -np.sum(stats.multivariate_normal.logpdf(centred, np.zeros(relationship.shape[0]), covariance))


fit = optimize.minimize(family_negative_loglik, np.log([0.5, 0.5]), args=(trait, relationship), method="Nelder-Mead")
sigma_g2, sigma_e2 = np.exp(fit.x)
sibling_r = np.corrcoef(trait[:, 2], trait[:, 3])[0, 1]
print(f"heritability by maximum likelihood: {sigma_g2 / (sigma_g2 + sigma_e2):.3f} (truth {true_h2});  "
      f"twice the sibling correlation: {2 * sibling_r:.3f}")

# %% [markdown]
# `stats.multivariate_normal.logpdf(rows, mean, covariance)` gives the log
# density of each family's four values under the model. **What you see.** The
# likelihood uses every pair in each family and recovers $h^2$ near 0.4; twice
# the sibling correlation is a rougher estimate from one pair type. Both
# assume that relatives share no environment beyond chance; siblings who grow
# up together do share one, which can inflate family-based heritability. How
# much depends on the trait: for 12 diseases in the UK Biobank simple family
# estimates were about 47% too high (Munoz et al. 2016), while across 17,804
# traits in twin studies the shared environment mostly played a small part
# (Polderman et al. 2015). [SNP](../../../docs/terms/snp.md) heritability from unrelated people ([LD](../../../docs/terms/linkage-disequilibrium.md) score
# regression, Module 43) avoids that but captures only effects tagged by
# common variants: for height, common SNPs explained 45% of the variance (Yang
# et al. 2010). The two estimates answer different questions.

# %% [markdown]
# ## What to take away
#
# 1. For one variant, the causal estimate is the Wald ratio $\beta_Y/\beta_X$,
#    with a delta-method SE.
# 2. Check instrument strength ($F > 10$); weak instruments give unstable
#    ratios biased toward the confounded estimate.
# 3. Remove outlying (pleiotropic) variants and check the direction with the
#    Steiger test.
# 4. Test indirect effects with a bootstrap interval rather than the Sobel
#    test, and get the causal order from design, not from the model.
# 5. Family heritability uses a kinship matrix in a variance-components model;
#    shared environment can inflate it.
#
# ## Sources
#
# - Burgess S, Butterworth A, Thompson SG (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. *Genetic Epidemiology* 37(7):658-665. [doi](https://doi.org/10.1002/gepi.21758)
# - Burgess S, Davies NM, Thompson SG (2016). Bias due to participant overlap in two-sample Mendelian randomization. *Genetic Epidemiology* 40(7):597-608. [doi](https://doi.org/10.1002/gepi.21998)
# - Burgess S, Thompson SG (2011). Avoiding bias from weak instruments in Mendelian randomization studies. *International Journal of Epidemiology* 40(3):755-764. [doi](https://doi.org/10.1093/ije/dyr036)
# - Hemani G, Tilling K, Davey Smith G (2017). Orienting the causal relationship between imprecisely measured traits using GWAS summary data. *PLoS Genetics* 13(11):e1007081. [doi](https://doi.org/10.1371/journal.pgen.1007081)
# - Kirmani S, et al. (2025). Epigenome-wide DNA methylation association study of CHIP provides insight into perturbed gene regulation. *Nature Communications* 16:4678. [doi](https://doi.org/10.1038/s41467-025-59333-w)
# - Lawlor DA, et al. (2008). Mendelian randomization: using genes as instruments for making causal inferences in epidemiology. *Statistics in Medicine* 27(8):1133-1163. [doi](https://doi.org/10.1002/sim.3034)
# - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
# - MacKinnon DP, Lockwood CM, Williams J (2004). Confidence limits for the indirect effect: distribution of the product and resampling methods. *Multivariate Behavioral Research* 39(1):99. [doi](https://doi.org/10.1207/s15327906mbr3901_4)
# - Maxwell SE, Cole DA (2007). Bias in cross-sectional analyses of longitudinal mediation. *Psychological Methods* 12(1):23-44. [doi](https://doi.org/10.1037/1082-989X.12.1.23)
# - Munoz M, et al. (2016). Evaluating the contribution of genetics and familial shared environment to common disease using the UK Biobank. *Nature Genetics* 48(9):980-983. [doi](https://doi.org/10.1038/ng.3618)
# - Polderman TJC, et al. (2015). Meta-analysis of the heritability of human traits based on fifty years of twin studies. *Nature Genetics* 47(7):702-709. [doi](https://doi.org/10.1038/ng.3285)
# - Preacher KJ, Hayes AF (2004). SPSS and SAS procedures for estimating indirect effects in simple mediation models. *Behavior Research Methods, Instruments, and Computers* 36(4):717-731. [doi](https://doi.org/10.3758/BF03206553)
# - Uddin MDM, et al. (2022). Clonal hematopoiesis of indeterminate potential, DNA methylation, and risk for coronary artery disease. *Nature Communications* 13:5350. [doi](https://doi.org/10.1038/s41467-022-33093-3)
# - Yang J, et al. (2010). Common SNPs explain a large proportion of the heritability for human height. *Nature Genetics* 42(7):565-569. [doi](https://doi.org/10.1038/ng.608)
# - Zhu Z, et al. (2018). Causal associations between risk factors and common diseases inferred from GWAS summary data. *Nature Communications* 9:224. [doi](https://doi.org/10.1038/s41467-017-02317-2)
#
# **Next:** [Module 44 Power and design for omics](44_power_and_design_for_omics.ipynb).
