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
#
# **Run this first.** It checks that every package the course uses is present and
# that random numbers are reproducible. If it ends with `ALL CHECKS PASSED`, every
# other module will run.
#
# ## What you will learn
#
# | Idea | Python |
# |---|---|
# | recording the environment that produced a result | `importlib.metadata.version` |
# | reproducible random numbers: seeds and independent streams | `np.random.default_rng`, `SeedSequence.spawn` |
# | where figures and results go | `results/python/<module>/` |
# | a smoke test of every library later modules use | |
#
# **Where this fits.** The foundations track (F1-F6) introduced the ideas; the
# core track makes them rigorous, one topic per module. This module checks the
# software and sets the house rules (seeds, saved figures, notebooks) that
# every later module relies on.
#
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show`, and the fill-in
# tools `___`, `exercise` and `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import platform
from importlib.metadata import version, PackageNotFoundError

OUT = setup("00_setup_and_environment")

# %% [markdown]
# ## 1. Record the environment
#
# Results can change across package versions (default multiple-testing methods,
# optimiser settings and random-number algorithms have all changed historically),
# so an analysis should first record **what produced it**.
#
# **What this cell does.** Prints the language version, the platform, and the
# version of every package the course uses; it lists any that are missing.
# **Output:** a table of versions.

# %%
REQUIRED = ["numpy", "scipy", "pandas", "matplotlib", "statsmodels", "scikit-learn", "lifelines"]
rows, missing = [], []
for pkg in REQUIRED:
    try:
        rows.append({"package": pkg, "version": version(pkg)})
    except PackageNotFoundError:
        rows.append({"package": pkg, "version": "MISSING"}); missing.append(pkg)
print(f"Python {sys.version.split()[0]} on {platform.platform()}")
show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** One row per package with its version. Keep this table with
# any result you report; `requirements.txt` / `environment.yml` (Python) and
# `requirements_R.txt` (R) at the top of the repository rebuild the environment.
#
# ## 2. Reproducible random numbers
#
# Simulations use pseudo-random numbers: a deterministic sequence that looks
# random, started from a **seed**. The same seed gives the same sequence.
#
# Python's recommended tool is a `Generator` object from `np.random.default_rng(seed)`, which you pass around explicitly; the older `np.random.seed()` changes one hidden global stream that any library can disturb.
#
# **What this cell does.** Draws 5 numbers, re-creates the same seed and draws
# again, and checks they are identical. **Output:** two rows of numbers and
# TRUE/FALSE.

# %%
a = np.random.default_rng(20260919).normal(0, 1, 5)
b = np.random.default_rng(20260919).normal(0, 1, 5)
print("first draw :", np.round(a, 4))
print("second draw:", np.round(b, 4))
print("identical  :", np.array_equal(a, b))

# %% [markdown]
# ### Independent streams for parallel work
#
# If a simulation runs on several workers, they must not share a stream or their
# "independent" replicates overlap. **What this cell does.** Creates four
# independent streams and draws 2,000 numbers from each; the plot shows the
# [correlation](../../../glossary.md#correlation) between every pair of streams (it should be near 0).

# %%
children = np.random.SeedSequence(12345).spawn(4)
streams = np.array([np.random.default_rng(s).normal(0, 1, 2000) for s in children])
corr = np.corrcoef(streams)
fig, ax = plt.subplots(figsize=(4.5, 3.8))
im = ax.imshow(corr, vmin=-1, vmax=1, cmap="coolwarm")
for i in range(4):
    for j in range(4):
        ax.text(j, i, f"{corr[i, j]:.2f}", ha="center", va="center", fontsize=9)
ax.set_xticks(range(4)); ax.set_yticks(range(4)); ax.grid(False)
ax.set_title("Correlation between 4 worker streams")
plt.colorbar(im, ax=ax)
show(fig, "streams")

# %% [markdown]
# **What you see.** 1 on the diagonal (each stream with itself) and about 0
# elsewhere: the streams are independent.
#
# ## 3. Where output goes
#
# Every module saves its figures to `results/python/<module name>/` at the
# top of the repository (or under `$STATS_OUT` if that variable is set) and, in a
# notebook, also shows them under the cell that drew them.
#
# **What this cell does.** Prints the folder where this module's figures are
# saved, which the setup step created. **Output:** one path.

# %%
print("this module's results folder:", OUT)

# %% [markdown]
# ## 4. Smoke test of every library
#
# Each check exercises the specific function later modules rely on.
# **What this cell does.** Runs eight small checks and records PASS/FAIL.
# **Output:** a table of checks.

# %%
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from lifelines import KaplanMeierFitter

rng = np.random.default_rng(7)
results = []
def record(name, ok):
    results.append({"check": name, "status": "PASS" if ok else "FAIL"})

x = rng.normal(0, 1, 30); y = rng.normal(0.5, 1.5, 30)
record("scipy Welch t-test", np.isfinite(st.ttest_ind(x, y, equal_var=False).pvalue))
df = pd.DataFrame({"y": np.concatenate([x, y]), "g": ["a"] * 30 + ["b"] * 30})
fit = smf.ols("y ~ g", df).fit()
record("OLS t equals pooled t-test (eq. 7.5)",
       np.isclose(abs(fit.tvalues["g[T.b]"]), abs(st.ttest_ind(x, y).statistic)))
padj = multipletests(rng.uniform(size=100), method="fdr_bh")[1]
record("Benjamini-Hochberg adjustment", np.all(padj <= 1))
glm = sm.GLM(rng.poisson(20, 40), np.ones((40, 1)), family=sm.families.Poisson(),
             offset=np.log(rng.uniform(0.8, 1.2, 40))).fit()
record("Poisson GLM with offset", glm.converged)
groups = np.repeat(np.arange(10), 6)
splits = list(GroupKFold(5).split(np.zeros((60, 1)), np.zeros(60), groups))
record("GroupKFold keeps donors intact", not any(set(groups[a]) & set(groups[b]) for a, b in splits))
record("LogisticRegression fits",
       hasattr(LogisticRegression(max_iter=500).fit(rng.normal(size=(60, 3)), rng.integers(0, 2, 60)), "coef_"))
km = KaplanMeierFitter().fit(rng.exponential(10, 50), rng.binomial(1, 0.7, 50))
record("lifelines Kaplan-Meier", km.survival_function_.shape[0] > 1)
fig, ax = plt.subplots(figsize=(4, 2.5)); ax.plot([0, 1], [0, 1]); ax.set_title("plotting works")
show(fig, "smoke_test")
record("matplotlib figure saved", (OUT / "smoke_test.png").exists())
checks = pd.DataFrame(results)
show_table(checks)

# %% [markdown]
# **What you see.** Every row should read PASS.
#
# **What this cell does.** Summarises the check table above: if any package is
# missing or failed it prints how to rebuild the image, otherwise it confirms
# the environment is ready. **Input:** the check table. **Output:** one line.

# %%
if missing or (checks["status"] == "FAIL").any():
    print("SOME CHECKS FAILED. Rebuild the image: docker build -f docker/Dockerfile.python -t learn-stats-py:1.0 .")
else:
    print("ALL CHECKS PASSED - the environment is ready for the whole course.")

# %% [markdown]
# # Problems
#
# ## Problem 1: Does the seed really fix the answer?
#
# A simulation result depends on the seed only through noise. Here is the mean
# of 1,000 standard-normal draws for one seed:
#
# **What this cell does.** Creates a random number generator with seed 1,
# draws 1,000 values from a [standard normal](../../../glossary.md#standard-normal-and-z-score) distribution and prints their
# mean. Run it twice: the same seed gives exactly the same numbers.
# **Output:** one line.

# %%
print(f"seed 1: mean = {np.random.default_rng(1).normal(0, 1, 1000).mean():+.4f}")

# %% [markdown]
# **Your task.** Compute the same mean for seeds 1 to 20, confirm that seed 1
# gives the value above, and plot the 20 means.
#
# **Hint.** Re-create the generator (`np.random.default_rng(s)`)
# inside the loop.
#
# **What you should see.** Seed 1 reproduces the value exactly; the 20 means
# scatter around 0 with SD about $1/\sqrt{1000} = 0.03$: the *conclusion* ("the
# mean is about 0") does not depend on the seed.

# %%
with exercise():
    means = [np.random.default_rng(___).normal(0, 1, 1000).mean() for s in range(1, 21)]
    print(f"seed 1 again: {means[0]:+.4f};  SD of the 20 means: {np.std(means):.4f}")
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.plot(range(1, 21), means, "o", color=COLORS["blue"]); ax.axhline(0, color="black")
    ax.set_xlabel("seed"); ax.set_ylabel("mean of 1000 draws"); ax.set_title("Different seeds, same conclusion")
    show(fig, "problem1_seeds")
## SOLUTION (uncomment to check)
# means = [np.random.default_rng(s).normal(0, 1, 1000).mean() for s in range(1, 21)]
# print(f"seed 1 again: {means[0]:+.4f};  SD of the 20 means: {np.std(means):.4f}")
# fig, ax = plt.subplots(figsize=(6, 3))
# ax.plot(range(1, 21), means, "o", color=COLORS["blue"]); ax.axhline(0, color="black")
# ax.set_xlabel("seed"); ax.set_ylabel("mean of 1000 draws"); ax.set_title("Different seeds, same conclusion")
# show(fig, "problem1_seeds")

# %% [markdown]
# **Explanation.** A seed fixes the numbers, not the truth. If a conclusion
# changes when you change the seed, the simulation was too small, which is the
# [Monte Carlo](../../../glossary.md#monte-carlo-simulation) error of Topic 40.
#
# ## What to take away
#
# 1. Record package versions with every result (Topic 35).
# 2. Seed right before results you report; use independent streams in parallel.
# 3. Figures are shown inline and saved under `results/python/<module>/`.
#
# **Next:** [Module 01](01_study_design_and_estimands.ipynb).
