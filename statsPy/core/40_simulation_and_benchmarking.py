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
# # Module 40: Designing a simulation study
#
# **Curriculum link:** Topic 40, equations (40.1)-(40.4a)
# ([Topic 40](../../../docs/topics/topic-40-designing-a-simulation-study.md))
# **Assumes:** `05`, `07`, `09`.
# **Reading order:** step 47 of 72, about 60 minutes.
#
# **Next:** [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In almost every module we did the same trick. We invented data, so we knew the truth. Then we ran a method many times and counted how often it was right. This is how we
# learned that a test with pseudoreplicates lies (Module 01) and that a classic [meta-analysis](../../../docs/terms/meta-analysis.md) interval is too short (Module 38).
#
# In real work you need this trick yourself: to choose between two tools, or to check a tool that nobody has checked for your design. But a simulation is also an experiment. **It can be too small, unfair,
# or answer the wrong question.** This module shows how to do it well.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | plan the study before the code: ADEMP | a table |
# | [bias](../../../docs/terms/bias.md), spread and total error, eqs. (40.1)-(40.2) | many datasets as rows of one array |
# | the error of the simulation itself, eqs. (40.3)-(40.4) | running averages |
# | same data for all methods, eq. (40.4a) | paired comparisons |
# | cases in which a method fails | a table of scenarios |
# | why new methods always seem to win | choosing the best of many variants |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots              # course library

course.setup("40_simulation_and_benchmarking")
rng = np.random.default_rng(40)

# %% [markdown]
# ## 1. Plan first: ADEMP
#
# Morris et al. (2019) read 100 articles from one statistics journal that contained at least one [simulation study](../../../docs/terms/monte-carlo-simulation.md), and they write that such studies are often poorly designed and reported. They suggest five points to write down *before* any code. Here is the plan for our main example.
#
# | Letter | Meaning | Our study |
# |---|---|---|
# | **A** | aims | Which [t-test](../../../docs/terms/t-test.md) is safe when the groups differ in size and in spread? |
# | **D** | data-generating mechanisms | two normal groups; we vary sizes and [standard deviations](../../../docs/terms/standard-deviation.md) |
# | **E** | [estimand](../../../docs/terms/estimand.md): the true value that we look for | the difference between the two means |
# | **M** | methods | Student's t-test and Welch's t-test (Module 07) |
# | **P** | performance measures | how often the test rejects when there is no difference (promised: 5%) |
#
# Without the E you cannot say if a result is right. Without the P you will choose the measure that looks best afterwards.

# %% [markdown]
# ## 2. Three numbers for an estimator
#
# Before the tests, a smaller question. To estimate a [variance](../../../docs/terms/variance.md) we divide the sum of squares by $n-1$. Why not by $n$, or by $n+1$? We simulate 50,000 datasets with $n = 10$ values and a true variance of 1.
#
# For the estimates $\hat\theta_1, \dots, \hat\theta_{n_{\text{sim}}}$ of the true value $\theta$ we compute (eqs. (40.1)-(40.2))
#
# $$\text{Bias} = \bar{\hat\theta} - \theta, \qquad \text{EmpSE} = \text{standard deviation of the } \hat\theta_j, \qquad \text{MSE} = \frac{1}{n_{\text{sim}}}\sum_j(\hat\theta_j-\theta)^2 \approx \text{Bias}^2 + \text{EmpSE}^2$$
#
# where $n_{\text{sim}}$ is the number of simulated datasets and $\bar{\hat\theta}$ the average estimate. **Bias**: wrong on average? **EmpSE** (empirical [standard error](../../../docs/terms/standard-error.md)): how much does it vary? **[MSE](../../../docs/terms/mean-squared-error.md)** (mean squared error): both together.

# %%
datasets = rng.normal(0, 1, (50000, 10))                                   # one dataset per row
squares = ((datasets - datasets.mean(axis=1, keepdims=True))**2).sum(axis=1)
estimates = {"divide by n - 1": squares / 9, "divide by n": squares / 10, "divide by n + 1": squares / 11}
course.show_table(pd.DataFrame({name: {"bias": e.mean() - 1, "EmpSE": e.std(ddof=1), "MSE": np.mean((e - 1)**2)} for name, e in estimates.items()}).T, digits=3)

fig, ax = plt.subplots(figsize=(7.5, 3.8))
for (name, e), colour in zip(estimates.items(), ["blue", "orange", "red"]):
    ax.hist(e, np.linspace(0, 3.5, 90), histtype="step", lw=2, density=True, color=plots.PALETTE[colour], label=name)
    ax.axvline(e.mean(), color=plots.PALETTE[colour], ls="--", lw=1)
ax.axvline(1, color="black", label="truth")
ax.set_xlabel("estimated variance (dashed: average)")
ax.set_ylabel("density")
ax.legend()
course.show(fig, "three_estimators")

# %% [markdown]
# **What you see.** Dividing by $n-1$ is right on average. Dividing by $n+1$ is too small on average, but it varies less, and its total error is the smallest.
#
# **So which is best?** It depends on the measure. This is why the P in ADEMP must be fixed before you look. For one variance in a report we want no bias. For thousands of genes, methods that accept a little bias to vary less are often better
# ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), Module 33).

# %% [markdown]
# ## 3. A simulation has its own error
#
# Now the t-tests. The small group has 10 patients and a standard deviation of 2. The large group has 30 patients and a standard deviation of 1. There is no difference between the means, so every
# rejection is a false alarm.
#
# The share of rejections $\hat p$ comes from a limited number of datasets, so it has a standard error. This is the **Monte Carlo standard error** (eq. (40.3)):
#
# $$\text{MCSE}(\hat p) = \sqrt{\frac{\hat p(1-\hat p)}{n_{\text{sim}}}}$$

# %%
def p_values(n_1, n_2, sd_1, sd_2, n_sim, difference=0):
    """Student and Welch p-values for n_sim datasets with two groups."""
    group_1, group_2 = rng.normal(difference, sd_1, (n_sim, n_1)), rng.normal(0, sd_2, (n_sim, n_2))
    return {"Student": stats.ttest_ind(group_1, group_2, axis=1).pvalue, "Welch": stats.ttest_ind(group_1, group_2, axis=1, equal_var=False).pvalue}

def mcse(p, n_sim):
    return np.sqrt(p * (1 - p) / n_sim)

results = p_values(10, 30, 2, 1, n_sim=5000)
for name, p in results.items():
    rate = np.mean(p < 0.05)
    print(f"{name}: {rate:.1%} false alarms, MCSE {mcse(rate, 5000):.2%}")

fig, ax = plt.subplots(figsize=(7.5, 4))
runs = np.arange(1, 5001)
ax.fill_between(runs, 0.05 - 2 * mcse(0.05, runs), 0.05 + 2 * mcse(0.05, runs), color="lightgrey", label="5%, plus or minus 2 MCSE")
for name, colour in [("Student", "red"), ("Welch", "blue")]:
    ax.plot(runs, np.cumsum(results[name] < 0.05) / runs, color=plots.PALETTE[colour], label=name)
ax.set_xscale("log")
ax.set_xlim(20, 5000)
ax.set_ylim(0, 0.3)
ax.set_xlabel("simulated datasets so far")
ax.set_ylabel("false alarms so far")
ax.legend()
course.show(fig, "running_rate")

# %% [markdown]
# **What you see.** Student's test gives about three times as many false alarms as promised. Welch's test is close to 5%. On the left side of the figure the lines jump around: with fewer than 100 datasets you can read almost
# anything from them.

# %% [markdown]
# ### Example 1: Is "4%" different from "5%"?
#
# **Goal.** A paper says: "Our method had 4% false alarms in 100 simulated datasets, so it is stricter than promised." Check this.

# %%
error = mcse(0.04, 100)
print(f"MCSE {error:.3f}, 95% interval {0.04 - 1.96 * error:.3f} to {0.04 + 1.96 * error:.3f}")

# %% [markdown]
# **What you see.** From almost 0 to 8%.
#
# **Why.** 4% of 100 are four datasets. One more or less is only luck. The paper has shown nothing.

# %% [markdown]
# ### Example 2: How many datasets do I need?
#
# **Goal.** We want to know a rate near 5% with an MCSE of half a percent. Solve eq. (40.3) for the number of datasets (eq. (40.4)): $n_{\text{sim}} = \hat p(1-\hat p)/\text{MCSE}^2$.

# %%
for target in [0.01, 0.005, 0.0025]:
    print(f"MCSE {target:.2%}: {0.05 * 0.95 / target**2:.0f} datasets")

# %% [markdown]
# **What you see.** 475, 1900 and 7600.
#
# **Why.** Half the error costs four times the work, as with patients.

# %% [markdown]
# ## 4. Give all methods the same data
#
# We want the *difference* between two methods. If each method gets its own datasets, one may have easier ones. If both get the same datasets, this luck is the same for both and cancels (eq. (40.4a)):
#
# $$\mathrm{Var}(\hat p_A - \hat p_B) = \mathrm{Var}(\hat p_A) + \mathrm{Var}(\hat p_B) - 2\,\mathrm{Cov}(\hat p_A, \hat p_B)$$
#
# where $\hat p_A$ and $\hat p_B$ are the results of the two methods and Cov is their [covariance](../../../docs/terms/covariance.md) (Module 10). We compare the [power](../../../docs/terms/power.md) of the two tests: two groups of 20 patients, equal spread, a true difference of 0.8. We repeat the whole simulation study 500 times, with
# 200 datasets each.

# %%
def power_difference(shared):
    first = p_values(20, 20, 1, 1, 200, difference=0.8)
    second = first if shared else p_values(20, 20, 1, 1, 200, difference=0.8)
    return np.mean(first["Student"] < 0.05) - np.mean(second["Welch"] < 0.05)

own = np.array([power_difference(False) for _ in range(500)])
same = np.array([power_difference(True) for _ in range(500)])
print(f"own datasets:  average difference {own.mean():+.3f}, standard deviation {own.std(ddof=1):.3f}")
print(f"same datasets: average difference {same.mean():+.3f}, standard deviation {same.std(ddof=1):.3f}")

fig, axes = plt.subplots(2, 1, figsize=(7.5, 4.6), sharex=True)
for ax, values, name, colour in [(axes[0], own, "each method has its own datasets", "orange"), (axes[1], same, "both methods have the same datasets", "blue")]:
    ax.hist(values, np.arange(-0.1625, 0.17, 0.005), color=plots.PALETTE[colour])
    ax.axvline(0, color="black", ls="--")
    ax.set_title(name)
    ax.set_ylabel("studies")
axes[1].set_xlabel("power of Student minus power of Welch")
fig.tight_layout()
course.show(fig, "same_data")

# %% [markdown]
# **What you see.** The two tests have almost the same power here. With separate datasets, a single study can still report a difference of 5 or even 10 points, in either direction. With the same datasets this cannot happen.
#
# Sharing the data costs nothing, and it makes the comparison many times more precise.

# %% [markdown]
# ## 5. Include a case that hurts
#
# If all methods pass every test, the test was too easy. We compare the two t-tests in four situations.

# %%
scenarios = {"equal sizes, equal spread": (20, 20, 1, 1), "equal sizes, unequal spread": (20, 20, 2, 1),
             "small group varies more": (10, 30, 2, 1), "small group varies less": (10, 30, 1, 2)}
rates = pd.DataFrame({name: {test: np.mean(p < 0.05) for test, p in p_values(*setting, n_sim=5000).items()} for name, setting in scenarios.items()}).T
course.show_table(rates, digits=3)

fig, ax = plt.subplots(figsize=(8, 3.6))
for i, (test, colour) in enumerate([("Student", "red"), ("Welch", "blue")]):
    ax.errorbar(rates[test], np.arange(4) + 0.2 * i - 0.1, xerr=1.96 * mcse(rates[test], 5000), fmt="o", capsize=3, color=plots.PALETTE[colour], label=test)
ax.axvline(0.05, color="black", ls="--", label="promised: 5%")
ax.set_yticks(range(4), rates.index)
ax.invert_yaxis()
ax.set_xlim(0, 0.25)
ax.set_xlabel("false alarms, with 95% Monte Carlo interval")
ax.legend()
course.show(fig, "scenarios")

# %% [markdown]
# **What you see.** With equal group sizes the two tests look the same. A study with only these two cases would say: "It does not matter which test you use." The other two cases show the truth. Student's test has too many
# false alarms when the small group varies more, and far too few when it varies less. Too few is not a gift: such a test also misses real effects.
#
# Always include a case with no effect, a case that is like your real data, and a case in which you expect trouble.

# %% [markdown]
# ## 6. Why does the new method always win?
#
# Most papers that present a new method say that it performs better than the existing ones (Buchka et al. 2021). Is progress that fast? Let us build a world without any progress. An old method and ten variants of a new method are all equally good: 70% accuracy. On each dataset the accuracy
# varies by chance, with a standard deviation of 5 points.
#
# The authors test the ten variants on five datasets and publish the best one. Then somebody else compares this variant with the old method on five new datasets.

# %%
own_test, new_test = [], []
for _ in range(3000):
    variants, old = rng.normal(70, 5, (10, 5)).mean(axis=1), rng.normal(70, 5, 5).mean()
    own_test.append(variants.max() - old)                                  # the paper: best variant minus old method
    new_test.append(rng.normal(70, 5, 5).mean() - rng.normal(70, 5, 5).mean())     # the same variant on new datasets
for name, values in [("in the paper", own_test), ("on new datasets", new_test)]:
    print(f"{name}: average gain {np.mean(values):+.1f} points, the new method wins in {np.mean(np.array(values) > 0):.0%} of the cases")

fig, ax = plt.subplots(figsize=(7.5, 3.8))
for values, name, colour in [(own_test, "in the paper", "red"), (new_test, "on new datasets", "blue")]:
    ax.hist(values, np.linspace(-12, 14, 66), color=plots.PALETTE[colour], alpha=0.6, label=name)
ax.axvline(0, color="black", ls="--")
ax.set_xlabel("accuracy: new method minus old method (points)")
ax.set_ylabel("papers")
ax.legend()
course.show(fig, "new_method_wins")

# %% [markdown]
# **What you see.** In the papers the new method wins about 9 times out of 10. On new datasets it wins half of the time, as it should, because it is not better.
#
# Nobody cheated here. Choosing the best variant after seeing the results is enough. It is the same mistake as choosing genes before [cross-validation](../../../docs/terms/cross-validation.md) (Module 31). Buchka et al. call this *optimistic bias* and give more sources: the choice of datasets, the choice of competitors, and more care for the own
# method. They show it with [normalization](../../../docs/terms/normalisation.md) methods for DNA methylation arrays.
#
# The cure is a **neutral comparison**. Boulesteix et al. (2013) give three conditions: the article is about the comparison and not about a new method; the authors are reasonably neutral; methods, datasets and measures are chosen in a rational way. Weber et al. (2019) give a
# full guide for benchmarks in computational biology.

# %% [markdown]
# ### Example 3: Read a benchmark figure
#
# **Goal.** A tool paper reports an accuracy of 74% for the new tool and 72% for the old one, both on the same 5 datasets. The differences per dataset are 5, -3, 4, 1 and 3 points. Is the new tool better?

# %%
differences = np.array([5, -3, 4, 1, 3])
result = stats.ttest_1samp(differences, 0)
low, high = result.confidence_interval()
print(f"mean difference {differences.mean():.0f} points, 95% interval {low:.1f} to {high:.1f}")

# %% [markdown]
# **What you see.** From -1.9 to 5.9 points.
#
# **Why.** The number of *datasets* counts here, and it is five. That each dataset has thousands of cells does not help (Module 01). And we do not know how many variants were tried.

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | before the code | write down ADEMP |
# | reporting any simulated rate | add the MCSE |
# | choosing the number of datasets | about 2,000 for a 5% rate; use eq. (40.4) |
# | comparing methods | same datasets for all |
# | choosing scenarios | no effect, realistic, and one that hurts |
# | two methods with different numbers of false alarms | do not compare their power before this is equal |
# | you made one of the methods | say so; fix the variant before the final comparison; use new datasets |
# | sharing the study | publish the code and the random seed |

# %% [markdown]
# ## What to take away
#
# 1. A simulation is an experiment. Plan it with ADEMP.
# 2. Bias, spread and MSE can choose different winners. Decide first what matters.
# 3. Every simulated number has an error. 100 datasets are too few for a 5% rate.
# 4. The same data for all methods makes the comparison fair and precise.
# 5. A test that everybody passes tells nothing.
# 6. The best of many variants looks good even if none is better.
#
# ## Sources
#
# - Boulesteix AL, Lauer S, Eugster MJ (2013). A plea for neutral comparison studies in computational sciences. *PLoS One* 8(4):e61562. [doi](https://doi.org/10.1371/journal.pone.0061562)
# - Buchka S, Hapfelmeier A, Gardner PP, Wilson R, Boulesteix AL (2021). On the optimistic performance evaluation of newly introduced bioinformatic methods. *Genome Biology* 22:152. [doi](https://doi.org/10.1186/s13059-021-02365-4)
# - Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)
# - Weber LM, et al. (2019). Essential guidelines for computational method benchmarking. *Genome Biology* 20:125. [doi](https://doi.org/10.1186/s13059-019-1738-8)
#
# **Next:** [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.ipynb).
