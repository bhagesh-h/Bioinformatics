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
# # Module 00: Setup, environment check, and house rules
#
# **Curriculum link:** `stats.md` -> Topic 35 (Reproducible statistical workflows)
# **Assumes:** the foundations `F1`-`F6`.
#
# **Next:** [Module 01 Study design and estimands](01_study_design_and_estimands.ipynb).

# %% [markdown]
# ## Where we are
#
# The foundations built the ideas one at a time, with small simulations and a
# few packages. The core track that starts here uses more of them:
# statsmodels for models, scikit-learn for prediction, lifelines for survival
# data. Before relying on them, this notebook checks that every one is
# installed and working, and sets three house rules that every later notebook
# follows: record the software that produced a result, control the random
# numbers, and keep figures in a known place.
#
# **Run this first.** If it ends with `ALL CHECKS PASSED`, every other module
# will run.

# %% [markdown]
# ## What you will learn
#
# | Idea | Python |
# |---|---|
# | recording the environment that produced a result | `importlib.metadata.version`, a library function `package_versions` |
# | reproducible random numbers: seeds and independent streams | `np.random.default_rng`, `np.random.SeedSequence(...).spawn` |
# | reading a matrix of numbers at a glance | a heatmap function for the library |
# | a smoke test of every package and of the course library | a small function that records PASS or FAIL |

# %% [markdown]
# ## 0. Setup
#
# Two new standard-library imports: `platform` describes the computer, and
# `importlib.metadata.version` reads the installed version of a package.

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "stats.md").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import platform                                    # platform: which computer and system
from importlib.metadata import version, PackageNotFoundError   # installed package versions
import numpy as np                                 # numpy: arrays, maths, random numbers
import pandas as pd                                # pandas: tables
import matplotlib.pyplot as plt                    # matplotlib: figures
from scipy import stats                            # scipy.stats: distributions and tests
import course                                      # course helpers: course.show(), course.check()
from course import ___, exercise                   # the blank and the problem wrapper
from biostat import plots                          # course library

results_folder = course.setup("00_setup_and_environment")

# %% [markdown]
# ## 1. Record the environment
#
# A result is only as reproducible as the software that made it. Default
# settings for [multiple testing](../../../glossary.md#multiple-testing), optimisers and random-number algorithms have
# all changed between package versions, so the same script can give a
# different answer next year. The first habit is to record what produced each
# result.
#
# `package_versions` asks Python for the installed version of each package
# and marks the missing ones. It goes into a library file for reproducibility
# tools, which Topic 34 extends.

# %%
# Saved in the course library as biostat/reproducibility.py
from importlib.metadata import version, PackageNotFoundError


def package_versions(packages):
    """A table with the installed version of each package ("MISSING" if absent)."""
    rows = []
    for package in packages:
        try:
            rows.append({"package": package, "version": version(package)})
        except PackageNotFoundError:
            rows.append({"package": package, "version": "MISSING"})
    return pd.DataFrame(rows)

# %%
REQUIRED = ["numpy", "scipy", "pandas", "matplotlib", "statsmodels", "scikit-learn", "lifelines"]
versions = package_versions(REQUIRED)
missing = list(versions.loc[versions["version"] == "MISSING", "package"])

print(f"Python {sys.version.split()[0]} on {platform.platform()}")
course.show_table(versions)

# %% [markdown]
# **What you see.** One row per package with its version. Keep this table
# with any result you report. `env/requirements.txt` (Python) and
# `env/r-packages.R` (R) rebuild the same environment, and the Docker images
# pin it.

# %% [markdown]
# ## 2. Reproducible random numbers
#
# Every simulation in the course uses random numbers, and every notebook so
# far started with `rng = np.random.default_rng(seed)`. Here is why.
# Computers make **pseudo-random** numbers: a fixed sequence that looks random,
# started from a **seed**. The same seed gives the same sequence. Python's
# recommended tool is a `Generator` object from `np.random.default_rng(seed)`,
# which you pass to the functions that need it (as our library functions take
# `rng`). The older `np.random.seed()` changes one hidden, shared stream that
# any package can disturb.

# %%
first = np.random.default_rng(20260919).normal(0, 1, 5)
second = np.random.default_rng(20260919).normal(0, 1, 5)
print("first draw :", np.round(first, 4))
print("second draw:", np.round(second, 4))
print("identical  :", np.array_equal(first, second))

# %% [markdown]
# **What you see.** The same five numbers twice.
#
# ### Independent streams for parallel work
#
# A large simulation is often split over several workers. If they share a
# stream, their "independent" repeats can overlap. `SeedSequence(seed).spawn(4)`
# makes four child seeds that give streams guaranteed not to overlap.
#
# To check that the four streams are unrelated we compute the
# [correlation](../../../glossary.md#correlation) between every pair: a 4 x 4
# **matrix** of numbers. A matrix is easiest to read as a **heatmap**: one
# coloured square per number, with a colour scale. Correlations, distances
# between samples and expression tables are all matrices, so the heatmap goes
# into the library. `ax.imshow(matrix)` draws the squares; the loop writes each
# number on its square.

# %%
# Saved in the course library as biostat/plots.py
def heatmap(ax, matrix, row_labels=None, column_labels=None, cmap="coolwarm",
            vmin=None, vmax=None, annotate=False, number_format="{:.2f}",
            colorbar_label="", title=""):
    """Draw a matrix as coloured squares, with an optional number on each.

    cmap        the colour scale: "coolwarm" (blue-white-red) suits values
                around 0, "viridis" suits values from low to high
    vmin, vmax  the values at the two ends of the colour scale
    annotate    True writes each value on its square, using number_format
    """
    matrix = np.asarray(matrix, dtype=float)
    image = ax.imshow(matrix, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    if annotate:
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                ax.text(j, i, number_format.format(matrix[i, j]), ha="center",
                        va="center", fontsize=8)
    if row_labels is not None:
        ax.set_yticks(range(len(row_labels)), row_labels)
    if column_labels is not None:
        ax.set_xticks(range(len(column_labels)), column_labels, rotation=90)
    ax.grid(False)
    ax.set_title(title)
    plt.colorbar(image, ax=ax, label=colorbar_label)
    return ax

# %%
child_seeds = np.random.SeedSequence(12345).spawn(4)
streams = np.array([np.random.default_rng(seed).normal(0, 1, 2000) for seed in child_seeds])
correlations = np.corrcoef(streams)
worker_names = [f"worker {i + 1}" for i in range(4)]

fig, ax = plt.subplots(figsize=(5, 4))
heatmap(ax, correlations, worker_names, worker_names, vmin=-1, vmax=1, annotate=True,
        colorbar_label="correlation", title="Correlation between 4 worker streams")
course.show(fig, "streams")

# %% [markdown]
# **What you see.** 1 on the diagonal (each stream with itself) and about 0
# everywhere else: the streams are independent.

# %% [markdown]
# ## 3. Where output goes
#
# Every notebook saves its figures to `results/python/<module name>/` at the
# top of the course folder (or under `$STATS_OUT` if that is set) and, in a
# notebook, also shows them under the cell that drew them. `course.setup`
# made the folder and returned it.

# %%
print("this module's results folder:", results_folder)

# %% [markdown]
# ## 4. Smoke test: every package, and the course library
#
# A **smoke test** runs each tool once on a tiny input, to check that it
# works at all before you rely on it. Each check below exercises a function a
# later module uses, plus one function from every file of the course library.
# `record` adds one PASS or FAIL row per check.

# %%
import statsmodels.api as sm                                 # statsmodels: GLMs and more
import statsmodels.formula.api as smf                        # statsmodels: formula interface
from statsmodels.stats.multitest import multipletests        # statsmodels: multiple testing
from sklearn.linear_model import LogisticRegression          # scikit-learn: prediction models
from sklearn.model_selection import GroupKFold               # scikit-learn: cross-validation
from lifelines import KaplanMeierFitter                      # lifelines: survival curves
from biostat import (distributions, estimation, models, probability,   # every library file
                     sampling, simulate, testing)

rng = np.random.default_rng(7)
checks = []


def record(name, passed):
    """Add one row to the smoke-test table."""
    checks.append({"check": name, "status": "PASS" if passed else "FAIL"})


x = rng.normal(0, 1, 30)
y = rng.normal(0.5, 1.5, 30)
record("scipy Welch t-test", np.isfinite(stats.ttest_ind(x, y, equal_var=False).pvalue))

two_groups = pd.DataFrame({"y": np.concatenate([x, y]), "g": ["a"] * 30 + ["b"] * 30})
ols_fit = smf.ols("y ~ g", data=two_groups).fit()
record("OLS t equals pooled t-test (eq. 7.5)",
       np.isclose(abs(ols_fit.tvalues["g[T.b]"]), abs(stats.ttest_ind(x, y).statistic)))

adjusted = multipletests(rng.uniform(size=100), method="fdr_bh")[1]
record("Benjamini-Hochberg adjustment", np.all(adjusted <= 1))

poisson_fit = sm.GLM(rng.poisson(20, 40), np.ones((40, 1)), family=sm.families.Poisson(),
                     offset=np.log(rng.uniform(0.8, 1.2, 40))).fit()
record("Poisson GLM with offset", poisson_fit.converged)

donors = np.repeat(np.arange(10), 6)
splits = list(GroupKFold(5).split(np.zeros((60, 1)), np.zeros(60), donors))
record("GroupKFold keeps donors intact",
       not any(set(donors[train]) & set(donors[test]) for train, test in splits))

classifier = LogisticRegression(max_iter=500).fit(rng.normal(size=(60, 3)), rng.integers(0, 2, 60))
record("LogisticRegression fits", hasattr(classifier, "coef_"))

kaplan_meier = KaplanMeierFitter().fit(rng.exponential(10, 50), rng.binomial(1, 0.7, 50))
record("lifelines Kaplan-Meier", kaplan_meier.survival_function_.shape[0] > 1)

record("library: distributions", abs(distributions.Normal(0, 1).sd() - 1) < 1e-12)
record("library: estimation", estimation.t_interval(rng.normal(0, 1, 20)).width() > 0)
record("library: models", abs(models.least_squares_line([0, 1, 2], [1, 3, 5])["slope"] - 2) < 1e-12)
record("library: probability", abs(probability.positive_predictive_value(0.5, 1, 1) - 1) < 1e-12)
record("library: sampling", len(sampling.sampling_distribution(np.arange(100.0), 5, rng, 10)) == 10)
record("library: simulate", len(simulate.clustered_sample(3, 4, 1, 1, rng)[0]) == 12)
record("library: testing", 0 < testing.permutation_test([1, 2, 3], [4, 5, 6], rng, 200)["p_value"] <= 1)

fig, ax = plt.subplots(figsize=(4, 2.5))
plots.hist_with_lines(ax, rng.normal(0, 1, 200), lines={"zero": 0}, title="plotting works")
course.show(fig, "smoke_test")
record("matplotlib figure saved", (results_folder / "smoke_test.png").exists())

check_table = pd.DataFrame(checks)
course.show_table(check_table)

# %% [markdown]
# **What you see.** Every row should read PASS. The last line sums it up:

# %%
if missing or (check_table["status"] == "FAIL").any():
    print("SOME CHECKS FAILED. Rebuild the image: "
          "docker build -f docker/Dockerfile.python -t learn-stats-py:1.0 .")
else:
    print("ALL CHECKS PASSED - the environment is ready for the whole course.")

# %% [markdown]
# With the tools checked, [Module 01](01_study_design_and_estimands.ipynb)
# goes back to the start of any study: deciding exactly what you want to
# estimate, before collecting a single number.
#
# # Problems

# %% [markdown]
# ## Problem 1: Does the seed really fix the answer?
#
# A simulation result depends on the seed only through noise. Here is the
# mean of 1,000 standard-normal draws for one seed:

# %%
print(f"seed 1: mean = {np.mean(np.random.default_rng(1).normal(0, 1, 1000)):+.4f}")

# %% [markdown]
# **Your task.** Compute the same mean for seeds 1 to 20, confirm that seed 1
# gives the value above, and plot the 20 means.
#
# **Hint.** Make a new generator inside the loop: `np.random.default_rng(seed)`.
#
# **What you should see.** Seed 1 reproduces the value exactly; the 20 means
# scatter around 0 with SD about $1/\sqrt{1000} = 0.03$. The *conclusion* ("the
# mean is about 0") does not depend on the seed.

# %%
with exercise():
    means = [np.mean(np.random.default_rng(___).normal(0, 1, 1000)) for seed in range(1, 21)]
    print(f"seed 1 again: {means[0]:+.4f};  SD of the 20 means: {np.std(means):.4f}")
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.plot(range(1, 21), means, "o", color=plots.PALETTE["blue"])
    ax.axhline(0, color="black")
    ax.set_xlabel("seed")
    ax.set_ylabel("mean of 1000 draws")
    ax.set_title("Different seeds, same conclusion")
    course.show(fig, "problem1_seeds")
## SOLUTION (uncomment to check)
# means = [np.mean(np.random.default_rng(seed).normal(0, 1, 1000)) for seed in range(1, 21)]
# print(f"seed 1 again: {means[0]:+.4f};  SD of the 20 means: {np.std(means):.4f}")
# fig, ax = plt.subplots(figsize=(6, 3))
# ax.plot(range(1, 21), means, "o", color=plots.PALETTE["blue"])
# ax.axhline(0, color="black")
# ax.set_xlabel("seed")
# ax.set_ylabel("mean of 1000 draws")
# ax.set_title("Different seeds, same conclusion")
# course.show(fig, "problem1_seeds")

# %% [markdown]
# **Explanation.** A seed fixes the numbers, not the truth. If a conclusion
# changes when you change the seed, the simulation was too small: that is the
# [Monte Carlo](../../../glossary.md#monte-carlo-simulation) error of Topic 40.

# %% [markdown]
# ## What to take away
#
# 1. Record package versions with every result (Topic 35).
# 2. Set a seed before results you report; use independent streams in
#    parallel work.
# 3. Figures are shown inline and saved under `results/python/<module>/`.
# 4. A heatmap shows a whole matrix at once; it is now `plots.heatmap`.
#
# **Next:** [Module 01](01_study_design_and_estimands.ipynb).
