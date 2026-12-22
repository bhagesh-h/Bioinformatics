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
# # Module 34: Diagnostics, sensitivity analysis, and reproducibility
#
# **Curriculum link:** Topics 34-35, equations (34.1)-(34.3)
# ([Topic 34](../../../docs/topics/topic-34-model-diagnostics-and-sensitivity-analysis.md),
# [Topic 35](../../../docs/topics/topic-35-reproducible-statistical-workflows.md))
# **Assumes:** `11`, `13`.
# **Reading order:** step 39 of 72, about 90 minutes.
#
# **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** We can now fit many models: linear (Module 11), for counts (Module 13), mixed, Cox, causal, Bayesian. In
# each of those modules there was a small check at the end. Module 33 let the fitted model make new data and compared them with
# the real ones.
#
# Here the checks are the main topic. A program always returns numbers, also when the model is wrong, one sample is broken, or the labels are mixed
# up. **How do we find out whether a result deserves belief?** We ask five questions:
#
# 1. Does the model fit the data?
# 2. Does one sample make the result?
# 3. Would another reasonable analysis say the same?
# 4. Does the pipeline find nothing when there is nothing?
# 5. Does the code do what we think it does?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [residuals](../../../docs/terms/residual.md) that work for counts, eq. (34.1) | distribution functions, a Q-Q plot |
# | influence: leave one sample out, eq. (34.2) | refitting in a loop |
# | the multiverse of analyses, eq. (34.3) | `itertools.product` |
# | negative control with shuffled labels | `rng.permutation` |
# | does a 95% interval cover 95%? | a simulation with its own error |
# | catching mixed-up samples | `assert` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib
import itertools                         # itertools: all combinations of choices

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import statsmodels.api as sm             # statsmodels: regression models
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, simulate, testing   # course library

course.setup("34_diagnostics_and_reproducibility")
rng = np.random.default_rng(34)

# %% [markdown]
# ## 1. Does the model fit? Residuals for counts
#
# In a [linear model](../../../docs/terms/linear-regression.md) we look at the residuals: measured minus fitted. For small counts this picture is useless. The counts
# are 0, 1, 2, ..., so the points fall on stripes, even when the model is right.
#
# The **[randomised quantile residual](../../../docs/terms/randomised-quantile-residual.md)** repairs this (eq. (34.1)). It asks: *how surprising is this count for the
# model?*
#
# $$r_i = \Phi^{-1}(u_i), \qquad u_i \sim \mathrm{Uniform}\big(F(y_i - 1),\; F(y_i)\big)$$
#
# where $y_i$ is the count, $F(y)$ is the chance of a count up to $y$ in the fitted model, $u_i$ is a random number between
# the two, and $\Phi^{-1}$ turns it into a value of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) distribution. The random number fills the gaps between the
# stripes. If the model is right, these residuals follow a standard [normal distribution](../../../docs/terms/normal-distribution.md).

# %%
# Saved in the course library as biostat/checks.py
import numpy as np
from scipy import stats


def quantile_residuals(counts, chance_up_to, rng):
    """Randomised quantile residuals, eq. (34.1). chance_up_to(y): fitted chance of a count of y or less."""
    counts = np.asarray(counts)
    return stats.norm.ppf(rng.uniform(chance_up_to(counts - 1), chance_up_to(counts)))


# %% [markdown]
# We simulate two genes in 300 cells. Both depend on a variable $x$ in the same way. The first follows a [Poisson](../../../docs/terms/poisson-distribution.md) distribution, the
# second has extra variation ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)). We fit a Poisson model to both.

# %%
from biostat import checks

x = rng.uniform(-1, 1.5, 300)
mean = np.exp(0.5 + 0.8 * x)
genes = {"gene 1 (Poisson)": rng.poisson(mean), "gene 2 (extra variation)": simulate.negative_binomial_counts(mean, 0.5, rng)}

fig, axes = plt.subplots(1, 4, figsize=(16, 3.8))
for column, (name, counts) in enumerate(genes.items()):
    fit = sm.GLM(counts, sm.add_constant(x), family=sm.families.Poisson()).fit()
    axes[column].scatter(fit.fittedvalues, counts - fit.fittedvalues, s=8, color="grey")
    axes[column].set_xlabel("fitted mean")
    axes[column].set_ylabel("count - fitted mean")
    axes[column].set_title(f"{name}\nordinary residuals")
    residuals = checks.quantile_residuals(counts, lambda y: stats.poisson.cdf(y, fit.fittedvalues), rng)
    axes[column + 2].scatter(stats.norm.ppf((np.arange(300) + 0.5) / 300), np.sort(residuals), s=8, color=plots.PALETTE["red" if column else "blue"])
    axes[column + 2].axline((0, 0), slope=1, color="black", ls="--")
    axes[column + 2].set_xlabel("expected if the model is right")
    axes[column + 2].set_ylabel("quantile residual")
    axes[column + 2].set_title(f"{name}\nquantile residuals")
    print(f"{name}: standard deviation of the quantile residuals {residuals.std(ddof=1):.2f} (should be 1)")
course.show(fig, "quantile_residuals")

# %% [markdown]
# **What you see.** The two pictures on the left show stripes and are hard to judge. On the right the answer is clear. Gene 1 follows the line. Gene 2
# leaves it at both ends: its counts are more extreme than the Poisson model allows. Its [standard errors](../../../docs/terms/standard-error.md) would be too small.
#
# Feng et al. (2020) compared residuals for count models in simulations. The [quantile](../../../docs/terms/quantile.md) residuals did better than the others at finding
# extra variation, wrong curves and too many zeros.

# %% [markdown]
# ## 2. Does one sample make the result?
#
# We leave out one sample, fit again, and see how much the answer moves. Then we put it back and leave out the next one. For
# a regression coefficient this change is called **dfbeta** (eq. (34.2)):
#
# $$\mathrm{dfbeta}_i = \hat\beta - \hat\beta^{(-i)}$$
#
# where $\hat\beta$ is the estimate from all samples and $\hat\beta^{(-i)}$ the estimate without sample $i$. The same trick
# works for every number that a pipeline returns.

# %%
# Saved in the course library as biostat/checks.py
def leave_one_out(estimate, n):
    """Change of a result when each sample is left out. estimate(keep): the result from the samples in keep."""
    everyone = np.arange(n)
    return np.array([estimate(everyone) - estimate(np.delete(everyone, i)) for i in everyone])


# %% [markdown]
# 20 samples in which a gene has nothing to do with age, and one sample from a very old donor with a very
# high value.

# %%
from biostat import checks

age = np.append(rng.uniform(20, 60, 20), 85)
ordinary = rng.normal(5, 1, 20)
fit = stats.linregress(age[:20], ordinary)
ordinary = ordinary - fit.slope * (age[:20] - age[:20].mean())            # take out the chance trend: the slope is exactly 0
expression = np.append(ordinary, 11)

def slope(keep):
    return stats.linregress(age[keep], expression[keep]).slope

change = checks.leave_one_out(slope, 21)
for name, keep in [("all 21 samples", np.arange(21)), ("without sample 21", np.arange(20))]:
    fit = stats.linregress(age[keep], expression[keep])
    print(f"{name}: slope {abs(fit.slope) if abs(fit.slope) < 1e-9 else fit.slope:.3f} per year, p = {fit.pvalue:.3f}")

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
axes[0].scatter(age[:20], expression[:20], color=plots.PALETTE["blue"])
axes[0].scatter(age[20], expression[20], color=plots.PALETTE["red"], s=70, label="sample 21")
for keep, colour in [(np.arange(21), "red"), (np.arange(20), "blue")]:
    fit = stats.linregress(age[keep], expression[keep])
    axes[0].axline((40, fit.intercept + 40 * fit.slope), slope=fit.slope, color=plots.PALETTE[colour], label="with sample 21" if colour == "red" else "without")
axes[0].set_xlabel("age")
axes[0].set_ylabel("expression")
axes[0].legend(loc="upper left")
axes[1].bar(np.arange(1, 22), change, color=[plots.PALETTE["grey"]] * 20 + [plots.PALETTE["red"]])
axes[1].set_xlabel("sample left out")
axes[1].set_ylabel("dfbeta of the slope")
course.show(fig, "leave_one_out")

# %% [markdown]
# **What you see.** The "age effect" is one sample. Do not delete it silently. Find out why it is different, and report the result
# with and without it.

# %% [markdown]
# ### Example 1: Large studies are not safe
#
# **Goal.** 1,000 patients, 500 per group, and a clear result with p near 0.01. How many patients must we remove until
# p is above 0.05? We remove those who help the result most.

# %%
group = np.repeat([0, 1], 500)
noise = rng.normal(size=1000)
noise -= np.where(group == 1, noise[group == 1].mean(), noise[group == 0].mean())
outcome = noise + 0.163 * group                                            # the difference is exactly 0.163

keep = np.ones(1000, bool)
removed = 0
print(f"all patients: p = {stats.ttest_ind(outcome[group == 1], outcome[group == 0]).pvalue:.3f}")
while stats.ttest_ind(outcome[keep & (group == 1)], outcome[keep & (group == 0)]).pvalue < 0.05:
    helpful = np.where(group == 1, outcome, -outcome)                      # high in group 1, low in group 0
    keep[np.argmax(np.where(keep, helpful, -np.inf))] = False
    removed += 1
print(f"p is above 0.05 after removing {removed} patients ({removed / 1000:.1%})")

# %% [markdown]
# **What you see.** A handful of patients, less than 1%, is enough.
#
# **Why.** The effect is small compared with the noise, so its whole support comes from a few unusual patients. Nothing is wrong
# with the data. Broderick et al. (2023) studied this in general. The results of several influential economics papers could be
# overturned by removing less than 1% of the sample, and the standard error did not warn of it.

# %% [markdown]
# ## 3. Would another reasonable analysis say the same?
#
# Every analysis contains choices: log or not, which [outlier](../../../docs/terms/outlier.md) rule, which [covariates](../../../docs/terms/covariate.md). Botvinik-Nezer et al. (2020) gave the same
# brain images and the same nine hypotheses to 70 teams. No two teams chose the same workflow, and the answers differed
# considerably.
#
# So do not run one analysis. Run *all* reasonable ones (Steegen et al. 2016). Their number is (eq. (34.3))
#
# $$S = \prod_c (\text{options in choice } c)$$
#
# where $c$ runs over the choices. Sorted by the size of the effect they form the **specification curve** (Simonsohn et al.
# 2020).
#
# Our example: a drug raises a biomarker in 100 patients. Three values in the control group are 15 times too high, because somebody used the wrong unit. The analyst
# does not know it. There are $2 \times 3 \times 2 = 12$ analyses. We divide each effect by the residual [standard deviation](../../../docs/terms/standard-deviation.md), so that they
# can be compared.

# %%
n = 100
drug = np.repeat([0, 1], n // 2)
patient_age = rng.normal(55, 10, n)
biomarker = np.exp(1 + 0.5 * drug + 0.02 * (patient_age - 55) + rng.normal(0, 0.5, n))
biomarker[:3] *= 15                                                        # the wrong unit

rows = []
for scale, limit, adjust in itertools.product(["raw", "log"], [np.inf, 3, 2], ["no", "yes"]):
    value = np.log(biomarker) if scale == "log" else biomarker
    keep = np.abs(value - value.mean()) / value.std(ddof=1) <= limit
    X = np.column_stack([np.ones(n), drug, patient_age])[:, :3 if adjust == "yes" else 2]
    fit = sm.OLS(value[keep], X[keep]).fit()
    low, high = fit.conf_int()[1] / np.sqrt(fit.scale)
    rows.append({"scale": scale, "outliers": "keep all" if limit == np.inf else f"drop beyond {limit} sd", "age": adjust, "effect": fit.params[1] / np.sqrt(fit.scale), "low": low, "high": high})
curve = pd.DataFrame(rows).sort_values("effect", ignore_index=True)
curve["clear effect"] = curve["low"] > 0
print(curve.groupby(["scale", "outliers"])["clear effect"].agg(["sum", "count"]).rename(columns={"sum": "interval above 0", "count": "analyses"}))

fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, height_ratios=[2, 1.3])
colours = [plots.PALETTE["blue"] if clear else "grey" for clear in curve["clear effect"]]
axes[0].vlines(curve.index, curve["low"], curve["high"], color=colours, lw=2)
axes[0].scatter(curve.index, curve["effect"], color=colours, zorder=3)
axes[0].axhline(0, color="black", ls="--")
axes[0].set_ylabel("effect in standard deviations")
choices = [("scale", "log"), ("outliers", "keep all"), ("outliers", "drop beyond 3 sd"), ("outliers", "drop beyond 2 sd"), ("age", "yes")]
for row, (choice, option) in enumerate(choices):
    used = curve[choice] == option
    axes[1].scatter(curve.index[used], np.full(used.sum(), row), color="black", s=30)
axes[1].set_yticks(range(len(choices)), [f"{choice}: {option}" for choice, option in choices])
axes[1].invert_yaxis()
axes[1].set_xlabel("analysis, sorted by effect")
course.show(fig, "specification_curve")

# %% [markdown]
# **What you see.** Each column is one complete analysis. The black dots tell its choices. The same patients give "no clear effect" (grey) and "clear effect"
# (blue). With the raw values and all patients kept, three wrong numbers hide the drug. On the log scale with outliers removed, it is
# clearly there.
#
# A reader who sees one analysis cannot know this. If the answer hangs on one choice, look at that choice. Here a simple plot of the
# data would show the three values. And decide the outlier rule *before* you see the result.

# %% [markdown]
# ### Example 2: How many analyses?
#
# **Goal.** Two normalisations, three filters, two sets of covariates, two transformations and two tests. How many analyses are
# possible?

# %%
print(f"S = 2 x 3 x 2 x 2 x 2 = {np.prod([2, 3, 2, 2, 2])}")

# %% [markdown]
# **What you see.** 48.
#
# **Why.** Choices multiply. Somebody who tries them and reports the best one will nearly always find something.

# %% [markdown]
# ## 4. Does the pipeline find nothing when there is nothing?
#
# In the laboratory you run a sample without template. If it gives a band, something is wrong. Data analysis has the same
# control. **Shuffle the group labels and run the whole pipeline again.** Now no gene has a reason to
# differ. Whatever is found is false.
#
# We test two pipelines on 2,000 genes with six samples per group. 100 genes are really changed. The counts have extra
# variation, as biological replicates do. Pipeline A uses a Poisson test, which ignores the extra variation. Pipeline B uses a [t-test](../../../docs/terms/t-test.md) on log counts.

# %%
n_genes = 2000
labels = np.repeat([0, 1], 6)
gene_mean = rng.uniform(20, 200, n_genes)
fold_change = np.where(np.arange(n_genes) < 100, 4, 1)
counts = simulate.negative_binomial_counts(gene_mean[:, None] * np.where(labels == 1, fold_change[:, None], 1), 0.2, rng)

def pipeline_a(counts, labels):                                            # Poisson: the variance is the mean
    first, second = counts[:, labels == 0].sum(axis=1), counts[:, labels == 1].sum(axis=1)
    return 2 * stats.norm.sf(np.abs(second - first) / np.sqrt(first + second))

def pipeline_b(counts, labels):                                            # t-test on log counts
    logs = np.log2(counts + 1)
    return stats.ttest_ind(logs[:, labels == 1], logs[:, labels == 0], axis=1).pvalue

def number_found(pvalues):
    return int(np.sum(testing.bh_adjust(pvalues) < 0.05))

rows = {}
shuffled = [rng.permutation(labels) for _ in range(20)]
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
for ax, (name, pipeline) in zip(axes, [("A: Poisson test", pipeline_a), ("B: t-test on logs", pipeline_b)]):
    after_shuffle = [number_found(pipeline(counts, new_labels)) for new_labels in shuffled]
    rows[name] = {"genes found, real labels": number_found(pipeline(counts, labels)), "genes found, shuffled labels (median of 20)": np.median(after_shuffle)}
    ax.hist(pipeline(counts, shuffled[0]), 20, color=plots.PALETTE["grey"])
    ax.axhline(n_genes / 20, color="black", ls="--")
    ax.set_xlabel("p-value")
    ax.set_ylabel("genes")
    ax.set_title(f"{name}, shuffled labels")
course.show_table(pd.DataFrame(rows).T, digits=0)
course.show(fig, "shuffled_labels")

# %% [markdown]
# **What you see.** With the real labels pipeline A finds far more genes. That looks like success. But it finds about as many
# when the labels are shuffled, so nearly all are false. Pipeline B finds most of the 100 changed genes, and nothing after
# shuffling. Its [p-values](../../../docs/terms/p-value.md) are flat, as they should be without any effect.
#
# This is not only a problem of toy pipelines. Li et al. (2022) shuffled labels in large human RNA-seq data sets. With a target of
# 5% false discoveries, DESeq2 and edgeR sometimes had more than 20%. So run this control on *your* data.
#
# You can do the opposite too, a **positive control**: does the pipeline find what must be there, such as genes of the Y
# chromosome between men and women? In observational studies a negative control can also be an outcome that the
# exposure cannot change (Lipsitch et al. 2010). If it seems to change, there is [confounding](../../../docs/terms/confounder.md).

# %% [markdown]
# ## 5. Does the 95% interval keep its promise?
#
# In a simulation we know the truth, so we can count how often an interval contains it. This share is the **coverage**. A
# simulation has its own error. With $B$ repeats and a coverage $c$, its standard error is
#
# $$\mathrm{SE} = \sqrt{\frac{c\,(1 - c)}{B}}$$
#
# Always report it (Morris et al. 2019). We test three intervals for a mean.

# %%
def coverage(draw, true_mean, critical_value, n, repeats=10_000):
    samples = draw((repeats, n))
    standard_error = samples.std(axis=1, ddof=1) / np.sqrt(n)
    return np.mean(np.abs(samples.mean(axis=1) - true_mean) <= critical_value(n) * standard_error)

def normal(size):
    return rng.normal(0, 1, size)

def skewed(size):
    return rng.lognormal(0, 1, size)

def from_z(n):
    return 1.96

def from_t(n):
    return stats.t.ppf(0.975, n - 1)

sizes = [5, 10, 30, 100]
covered = pd.DataFrame({"1.96, normal data": [coverage(normal, 0, from_z, n) for n in sizes],
                        "t, normal data": [coverage(normal, 0, from_t, n) for n in sizes],
                        "t, skewed data": [coverage(skewed, np.exp(0.5), from_t, n) for n in sizes]}, index=[f"n = {n}" for n in sizes])
course.show_table(covered, digits=3)

fig, ax = plt.subplots(figsize=(7.5, 4))
for name, colour in zip(covered, ["orange", "blue", "red"]):
    error = 1.96 * np.sqrt(covered[name] * (1 - covered[name]) / 10_000)
    ax.errorbar(range(4), covered[name], yerr=error, fmt="o-", capsize=4, color=plots.PALETTE[colour], label=name)
ax.axhline(0.95, color="black", ls="--")
ax.set_xticks(range(4), covered.index)
ax.set_ylabel("coverage")
ax.legend(loc="lower right")
course.show(fig, "coverage")

# %% [markdown]
# **What you see.** For normal data the t interval stays close to 95% at every size. With 1.96 instead of the t value, small samples get intervals that are
# too short. With [skewed](../../../docs/terms/skewness.md) data even the t interval misses too often, even at 100.

# %% [markdown]
# ### Example 3: Is 93% a problem?
#
# **Goal.** A simulation with 2,000 repeats gives a coverage of 0.93. Is the interval bad, or is this only the error of the
# simulation?

# %%
standard_error = np.sqrt(0.95 * 0.05 / 2000)
print(f"standard error {standard_error:.4f}; 0.93 is {(0.95 - 0.93) / standard_error:.1f} standard errors below 0.95")

# %% [markdown]
# **What you see.** It is 4.1 standard errors away.
#
# **Why.** The error of the simulation alone rarely gives more than 2. So the interval really covers too little. With only
# 100 repeats we could not have said this.

# %% [markdown]
# ## 6. Does the code do what we think?
#
# The worst mistakes give no error message. Here is a common one. The counts are in one file and the sample table in another, in a *different
# order*. We use the data and pipeline B of section 4.

# %%
names = [f"S{i:02d}" for i in range(1, 13)]
count_table = pd.DataFrame(counts, columns=names)
sample_table = pd.DataFrame({"group": labels}, index=names).iloc[[0, 6, 1, 7, 2, 8, 3, 9, 4, 10, 5, 11]]   # sorted in another way
print("order in the count table: ", *count_table.columns)
print("order in the sample table:", *sample_table.index)

wrong = number_found(pipeline_b(count_table.to_numpy(), sample_table["group"].to_numpy()))
matched = sample_table.loc[count_table.columns]                            # look up each sample by its name
assert list(matched.index) == list(count_table.columns)                    # stop here if this is ever not true
right = number_found(pipeline_b(count_table.to_numpy(), matched["group"].to_numpy()))
print(f"\ngenes found, tables used as they are: {wrong}\ngenes found, matched by name:           {right}")

# %% [markdown]
# **What you see.** Without matching, the code runs without complaint, and the changed genes are gone. You would conclude that the treatment does nothing. The line with
# `assert` costs one second and stops the program if the names do not agree.
#
# Files can also change silently. Excel turns some gene names into dates. Abeysooriya et al. (2021) found such errors
# in 30.9% of the papers that published gene lists as Excel files.

# %% [markdown]
# ### Example 4: Testing your own function
#
# **Goal.** You wrote a t statistic by hand. How can you trust it? Test things that *must* be true.

# %%
def my_t(a, b):
    pooled = ((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2)
    return (a.mean() - b.mean()) / np.sqrt(pooled * (1 / len(a) + 1 / len(b)))

a, b = rng.normal(1, 1, 8), rng.normal(0, 2, 11)
tests = {"same answer as a trusted program": np.isclose(my_t(a, b), stats.ttest_ind(a, b).statistic),
         "adding 100 to everything changes nothing": np.isclose(my_t(a + 100, b + 100), my_t(a, b)),
         "swapping the groups changes the sign": np.isclose(my_t(b, a), -my_t(a, b)),
         "identical groups give 0": np.isclose(my_t(a, a), 0),
         "same seed, same numbers": np.array_equal(np.random.default_rng(1).normal(size=5), np.random.default_rng(1).normal(size=5))}
for name, passed in tests.items():
    print("PASS" if passed else "FAIL", " ", name)

# %% [markdown]
# **What you see.** All five pass.
#
# **Why.** One comparison can be right by luck. Properties that must hold for any data catch many kinds of errors.
#
# The last step is that *others* can run your code. Trisovic et al. (2022) ran more than 9,000 published R files in a clean
# environment. 74% stopped with an error. After automatic cleaning it was still 56%. What helps: a fixed seed, relative paths,
# a list of package versions, and a container such as the Docker image of this course (Module 00).

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | you fitted a model to counts | Q-Q plot of the quantile residuals |
# | few samples | leave each one out and compare the results |
# | you made choices (you always do) | run all reasonable combinations and show the curve |
# | any gene-wise pipeline | shuffle the labels about 20 times |
# | a new method or an unusual setting | simulate data with a known answer, report the error of the simulation |
# | two tables meet | match by name and `assert` |
# | before you publish | run everything once in a clean container |

# %% [markdown]
# ## What to take away
#
# 1. A program returns numbers for a wrong model too. Look at residuals that work for your type of data.
# 2. One sample can make a result. In large studies less than 1% of the samples can decide.
# 3. One analysis is one of many. Show how much the answer depends on the choices.
# 4. Shuffled labels must give no discoveries. This finds broken pipelines quickly.
# 5. "95%" is a claim. You can check it by simulation.
# 6. The most dangerous errors are silent. Match samples by name and test your functions.
#
# ## Sources
#
# - Abeysooriya M, Soria M, Kasu MS, Ziemann M (2021). Gene name errors: lessons not learned. *PLoS Computational Biology* 17(7):e1008984. [doi](https://doi.org/10.1371/journal.pcbi.1008984)
# - Botvinik-Nezer R, et al. (2020). Variability in the analysis of a single neuroimaging dataset by many teams. *Nature* 582:84-88. [doi](https://doi.org/10.1038/s41586-020-2314-9)
# - Broderick T, Giordano R, Meager R (2023). An automatic finite-sample robustness metric: when can dropping a little data make a big difference? arXiv:2011.14999. [doi](https://doi.org/10.48550/arXiv.2011.14999)
# - Feng C, Li L, Sadeghpour A (2020). A comparison of residual diagnosis tools for diagnosing regression models for count data. *BMC Medical Research Methodology* 20:175. [doi](https://doi.org/10.1186/s12874-020-01055-2)
# - Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
# - Lipsitch M, Tchetgen Tchetgen E, Cohen T (2010). Negative controls: a tool for detecting confounding and bias in observational studies. *Epidemiology* 21(3):383-388. [doi](https://doi.org/10.1097/EDE.0b013e3181d61eeb)
# - Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)
# - Simonsohn U, Simmons JP, Nelson LD (2020). Specification curve analysis. *Nature Human Behaviour* 4:1208-1214. [doi](https://doi.org/10.1038/s41562-020-0912-z)
# - Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W (2016). Increasing transparency through a multiverse analysis. *Perspectives on Psychological Science* 11(5):702-712. [doi](https://doi.org/10.1177/1745691616658637)
# - Trisovic A, Lau MK, Pasquier T, Crosas M (2022). A large-scale study on research code quality and execution. *Scientific Data* 9:60. [doi](https://doi.org/10.1038/s41597-022-01143-6)
#
# **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.ipynb).
