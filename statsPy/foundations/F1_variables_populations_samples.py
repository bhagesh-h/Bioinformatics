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
# # Foundations 1: Variables, populations, and samples
#
# **Curriculum link:** `stats.md` -> Part 0, §0.2-§0.3
# ([0.2 Variables](../../../stats.md#02-variables-the-things-you-measure),
# [0.3 Populations and samples](../../../stats.md#03-populations-and-samples))
# **Assumes:** nothing. This is the first module; it also teaches the first
# pieces of Python.
#
# **Next:** [F2 Probability basics](F2_probability_basics.ipynb).
#
# ## The one idea
#
# You measure a few things and want to say something about all the things. The
# gap between the handful you measured (the **sample**) and everything you care
# about (the **population**) is what statistics is for.
#
# In real research you never see the population. Here we cheat: we *invent* one,
# so we know the true answer, then take samples from it and watch how close they
# get. Every later module is a more sophisticated version of this.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a [variable](../../../glossary.md#variable), a [unit](../../../glossary.md#unit), and what $n$ counts | making a table (`pd.DataFrame`) |
# | the [types of variable](../../../glossary.md#continuous-variable) and what arithmetic each allows | random numbers (`rng.normal`) |
# | [population](../../../glossary.md#population) vs [sample](../../../glossary.md#sample); [parameter](../../../glossary.md#parameter) vs [statistic](../../../glossary.md#statistic) | loops and repeating an experiment |
# | [bias](../../../glossary.md#bias) vs precision; why the sample *size*, not the *fraction*, matters | drawing a histogram |
#
# ## How to use this notebook
#
# Run the cells from top to bottom (Shift+Enter in Jupyter).
# Each code cell is preceded by a note saying **what it does**, **what goes in**
# and **what comes out**, and followed by a note on **what you see**. Figures
# appear under the cell that draws them and are also saved to
# `results/python/F1_variables_populations_samples/`.
#
# The **problems** at the end are fill-in-the-blank: replace each
# `___` with the right code and run the cell. A full solution is under
# each problem, commented out.

# %% [markdown]
# **Where this fits.** This is the first step of the story. Before any formula
# we fix what is measured (a variable), on whom (the sample) and what we want
# to learn about (the population). Every later module asks how a number
# computed from a sample tells us about a population; F2 adds the language of
# uncertainty, [probability](../../../glossary.md#probability).
#
# ## 0. Setup
#
# **What this cell does.** It finds the top folder of the course (the one that
# contains `stats.md`), loads the helper file `statsPy/course.py`,
# creates the output folder, and fixes the random seed.
#
# **Inputs:** none. **Output:** the path of the results folder.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `x = 5` | `x <- 5` | store the value 5 under the name `x` (an *assignment*) |
# | `# text` | `# text` | a comment: ignored by the computer, written for you |
# | `import numpy as np` | `library(...)` | load a package of extra functions |
# | `rng = np.random.default_rng(1)` | `set.seed(1)` | fix the starting point of the random number generator |
#
# A **seed** makes "random" numbers repeatable: run the notebook twice and you
# get the same numbers. Change the seed and every number changes, but every
# *conclusion* in this notebook stays the same. That is the point.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("F1_variables_populations_samples")
rng = np.random.default_rng(1)       # the seed: 1
print("results folder:", OUT)

# %% [markdown]
# ## 1. A variable is something that varies
#
# A dataset is a table: **one row per unit** (here, a mouse) and **one column per
# [variable](../../../glossary.md#variable)** (something you measured or recorded).
# Almost every dataset in biology is laid out this way.
#
# **What this cell does.** It invents measurements for 8 mice and puts them in a
# table.
#
# **Inputs:** the number of mice, `n_mice = 8`. **Output:** a table with 8 rows
# and 6 columns.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `rng.normal(24, 2, 8)` | `rnorm(8, 24, 2)` | 8 random numbers from a bell curve with mean 24 and SD 2 (note the different order of the arguments) |
# | `rng.integers(0, 2, 8)` | `rbinom(8, 1, 0.5)` | 8 random 0s and 1s |
# | `rng.choice(["I","II","III"], 8)` | `sample(c("I","II","III"), 8, replace = TRUE)` | pick 8 labels at random |
# | `["control"] * 4` | `rep("control", 4)` | repeat a value 4 times |
# | `np.round(x, 1)` | `round(x, 1)` | round to 1 decimal place |
# | `pd.DataFrame({"a": ..., "b": ...})` | `data.frame(a = ..., b = ...)` | a table whose columns are named `a` and `b` |

# %%
n_mice = 8
mice = pd.DataFrame({
    "mouse":     [f"m{i + 1}" for i in range(n_mice)],   # m1, m2, ..., m8
    "treatment": ["control"] * 4 + ["drug"] * 4,
    "weight_g":  np.round(rng.normal(24, 2, n_mice), 1),
    "marker":    np.round(rng.normal(12, 1.5, n_mice), 1),
    "responded": rng.integers(0, 2, n_mice),              # 0 = no, 1 = yes
    "grade":     rng.choice(["I", "II", "III"], n_mice),
})
show_table(mice)

# %% [markdown]
# **What you see.** Eight rows, one per mouse. The **unit** is the mouse, so the
# sample size is $n = 8$.
#
# Deciding what the unit is turns out to be the hardest and most important
# question in experimental biology. Had we imaged 20 cells per mouse, the table
# would have 160 rows but still only 8 units, because cells from one mouse are
# not independent of each other. Counting 160 rows as 160 independent
# observations is called [pseudoreplication](../../../glossary.md#pseudoreplication);
# it is the most common fatal error in published biology (Topic 1, exercise E1,
# and problem 3 below).
#
# ## 2. The type of a variable decides what arithmetic is allowed
#
# Each column above is a different **type** of variable, and the type decides
# which summaries and methods make sense:
#
# | Column | Type | Average it? | Why |
# |---|---|---|---|
# | `weight_g`, `marker` | [continuous](../../../glossary.md#continuous-variable) | yes | any value in a range; differences mean something |
# | `responded` | [binary](../../../glossary.md#binary-variable) | yes (!) | coded 0/1, so the average is the proportion of 1s |
# | `grade` | [ordinal](../../../glossary.md#ordinal-variable) | careful | ordered, but is III minus II the same step as II minus I? |
# | `treatment` | [categorical](../../../glossary.md#categorical-variable) | no | labels, not quantities |
#
# The binary row deserves a formula. The **[mean](../../../glossary.md#mean)** of $n$
# values $y_1, \dots, y_n$ is
#
# $$\bar y = \frac{1}{n}\sum_{i=1}^{n} y_i$$
#
# where $\bar y$ ("y-bar") is the mean, $y_i$ the value of unit $i$, and
# $\sum_{i=1}^{n}$ means "add up over $i = 1$ to $n$". If every $y_i$ is 0 or 1,
# the sum counts the 1s, so $\bar y$ is the **proportion** of 1s (eqs. (0.1)
# and (0.2) in `stats.md`).
#
# **What this cell does.** It computes the mean of `responded` two ways (as a
# mean, and as count / n) and counts the categories of `grade`.
#
# **Inputs:** the `mice` table. **Output:** two equal numbers, and a count per grade.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `mice["responded"]` | `mice$responded` | one column of the table |
# | `x.mean()` or `np.mean(x)` | `mean(x)` | the average |
# | `x.sum()` | `sum(x)` | the total |
# | `x.value_counts()` | `table(x)` | how many times each value occurs |
# | `print(f"text {x:.3f}")` | `cat(sprintf("text %.3f\n", x))` | print text with a number rounded to 3 decimals |

# %%
responded = mice["responded"]
print(f"mean of responded        = {responded.mean():.3f}")
print(f"number of 1s / n_mice    = {responded.sum()} / {n_mice} = {responded.sum() / n_mice:.3f}")
print("\ncounts of each grade:")
print(mice["grade"].value_counts().sort_index())

# %% [markdown]
# **What you see.** The two numbers are identical: the mean of a 0/1 variable
# *is* a proportion. That small trick lets yes/no [outcomes](../../../glossary.md#outcome) use the same
# machinery as measurements ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13).
#
# The categorical case is where software can mislead you: if `treatment` had been
# coded 1 and 2 instead of "control" and "drug", every function would happily
# return an "average treatment" of 1.5 and never warn you.
#
# Here are the types side by side. Each is drawn in the way that suits it: a
# histogram for continuous values, bars for counts of categories.
#
# **What this cell does.** It draws four small panels, one per column type.
# **Inputs:** the `mice` table. **Output:** one figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `fig, ax = plt.subplots(1, 4)` | `par(mfrow = c(1, 4))` | a figure with 1 row of 4 panels |
# | `ax[0].hist(x)` | `hist(x)` | a histogram: how many values fall in each interval |
# | `ax[1].bar(labels, heights)` | `barplot(heights)` | bars of given heights |
# | `show(fig, "name")` | `show_plot("name", function() {...})` | the course helper: display the figure and save it |

# %%
fig, ax = plt.subplots(1, 4, figsize=(12, 3))
ax[0].hist(mice["weight_g"], bins=np.arange(18, 31, 1), color=COLORS["blue"])
ax[0].set_title("weight_g: continuous"); ax[0].set_xlabel("grams")
counts = responded.value_counts().sort_index()
ax[1].bar(["0 = no", "1 = yes"], [counts.get(0, 0), counts.get(1, 0)], color=COLORS["green"])
ax[1].set_title("responded: binary")
g = mice["grade"].value_counts().reindex(["I", "II", "III"], fill_value=0)
ax[2].bar(g.index, g.values, color=COLORS["red"])
ax[2].set_title("grade: ordinal (ordered)")
t = mice["treatment"].value_counts()
ax[3].bar(t.index, t.values, color=COLORS["purple"])
ax[3].set_title("treatment: categorical")
for a in ax:
    a.set_ylabel("number of mice")
show(fig, "variable_types")

# %% [markdown]
# **What you see.** With only 8 mice every panel is rough; that is what small
# samples look like. Notice that only the first panel has a numeric axis along
# the bottom: the other three are counts of labels.
#
# ## 3. Inventing a population
#
# The **population** is every unit you would like to say something about: all
# mice of this strain, all patients with this disease. A number that describes the
# whole population is a **[parameter](../../../glossary.md#parameter)**. The two we
# use most are the population mean and standard deviation,
#
# $$\mu = \frac{1}{N}\sum_{j=1}^{N} y_j, \qquad \sigma = \sqrt{\frac{1}{N}\sum_{j=1}^{N} (y_j - \mu)^2}$$
#
# where $N$ is the number of units in the population, $y_j$ the value of unit
# $j$, $\mu$ ("mu") the population mean and $\sigma$ ("sigma") the population
# [standard deviation](../../../glossary.md#standard-deviation): the typical distance
# of a value from $\mu$. **Greek letters are the truth**: fixed, and in real life
# unknown.
#
# **What this cell does.** It creates a population of 100,000 mouse weights with
# true mean 24 g and true SD 2 g, then computes $\mu$ and $\sigma$ from it.
#
# **Inputs:** `POP_SIZE`, `TRUE_MEAN`, `TRUE_SD`. **Output:** $\mu$ and $\sigma$
# of the invented population (close to, not exactly, 24 and 2, because the
# 100,000 values are random).
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `100_000` | `100000` | a number; Python allows `_` as a thousands separator |
# | `x.std()` | `sqrt(mean((x - mean(x))^2))` | the SD dividing by $N$ (population formula above) |
# | `len(x)` | `length(x)` | how many values |

# %%
POP_SIZE = 100_000
TRUE_MEAN = 24.0
TRUE_SD = 2.0
population = rng.normal(TRUE_MEAN, TRUE_SD, POP_SIZE)
mu = population.mean()
sigma = population.std()                 # divides by N: the population formula
print(f"population size N = {len(population):,}")
print(f"mu    = {mu:.4f}  (the true mean)")
print(f"sigma = {sigma:.4f}  (the true SD)")

# %% [markdown]
# **What you see.** $\mu$ and $\sigma$ are almost exactly 24 and 2. From now on
# these are *the truth*, and everything below is about how well a small sample
# can recover them.
#
# Before using any summary, look at the whole population. A
# **[histogram](../../../glossary.md#histogram)** splits the range of values into
# intervals (bins) and draws a bar for how many values fall in each.
#
# **What this cell does.** It draws a histogram of all 100,000 weights with a red
# line at $\mu$ and arrows one SD either side. **Output:** one figure.

# %%
fig, ax = plt.subplots()
ax.hist(population, bins=60, color=COLORS["grey"], alpha=0.7)
ax.axvline(mu, color=COLORS["red"], lw=2, label=f"true mean mu = {mu:.2f}")
top = ax.get_ylim()[1]
ax.annotate("", xy=(mu + sigma, top * 0.55), xytext=(mu, top * 0.55),
            arrowprops=dict(arrowstyle="<->", color=COLORS["red"]))
ax.text(mu + sigma + 0.2, top * 0.55, f"sigma = {sigma:.2f} g", va="center", color=COLORS["red"])
ax.set_xlabel("weight (g)"); ax.set_ylabel("number of mice")
ax.set_title("The population: 100,000 mice")
ax.legend()
show(fig, "population")

# %% [markdown]
# **What you see.** A symmetric bell shape centred on $\mu = 24$ g. Most mice
# weigh within one $\sigma$ of the mean (22 to 26 g) and very few beyond 30 g. This
# shape is the [normal distribution](../../../glossary.md#normal-distribution), which
# F3 introduces properly.
#
# ## 4. One sample: a noisy glimpse of the truth
#
# A real experiment measures a **sample**: a few units drawn from the
# population. A number computed from the sample is a
# **[statistic](../../../glossary.md#statistic)**, and it [estimates](../../../glossary.md#estimate) the matching
# parameter: the sample mean $\bar y$ estimates $\mu$. **Latin letters are your
# estimates**: known, but different in every experiment.
#
# **What this cell does.** It draws 10 mice at random from the population and
# computes their mean.
#
# **Inputs:** `population`, the sample size `n = 10`. **Output:** the 10 weights,
# their mean $\bar y$, and the error $\bar y - \mu$.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `rng.choice(pop, 10, replace=False)` | `sample(pop, 10)` | 10 different units picked at random (no unit twice) |
# | `np.round(x, 1)` | `round(x, 1)` | round for printing |

# %%
sample10 = rng.choice(population, 10, replace=False)
ybar = sample10.mean()
print("the 10 weights:", np.round(sample10, 1))
print(f"sample mean ybar = {ybar:.3f}")
print(f"error ybar - mu  = {ybar - mu:+.3f}")

# %% [markdown]
# **What you see.** $\bar y$ is close to 24 but not equal to it. The error is not
# a mistake; it is what sampling does. The picture below puts the 10 mice on top
# of the population.
#
# **What this cell does.** It draws the population histogram (as a density, so
# it shares a scale with the points), the 10 sampled weights as blue dots, the
# true mean (red) and the sample mean (blue dashed). **Output:** one figure.

# %%
fig, ax = plt.subplots()
ax.hist(population, bins=60, color=COLORS["grey"], alpha=0.35, density=True)
ax.set_ylim(0, ax.get_ylim()[1] * 1.4)                 # head-room for the legend
ax.plot(sample10, np.full(10, 0.01), "o", color=COLORS["blue"], ms=8, label="one sample, n = 10")
ax.axvline(mu, color=COLORS["red"], lw=2, label=f"mu = {mu:.2f} (truth)")
ax.axvline(ybar, color=COLORS["blue"], lw=2, ls="--", label=f"ybar = {ybar:.2f} (estimate)")
ax.set_xlabel("weight (g)"); ax.set_ylabel("density"); ax.set_yticks([])
ax.set_title("One sample is a noisy glimpse of the population")
ax.legend()
show(fig, "one_sample")

# %% [markdown]
# ## 5. Samples of different sizes
#
# Does a bigger sample give a better answer? Try several sizes.
#
# **What this cell does.** For each sample size in the list, it draws a sample,
# computes its mean, and records the error. A **loop** repeats the same lines
# once for each value in a list.
#
# **Inputs:** the list of sizes 3, 10, 30, 100, 1000. **Output:** a table with one
# row per size.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `for n in [3, 10]:` + indented lines | `for (n in c(3, 10)) { ... }` | repeat the lines once with `n = 3`, once with `n = 10` |
# | `rows.append(...)` | `rows[[length(rows) + 1]] <- ...` | add an item to the end of a list |
# | `pd.DataFrame(rows)` | `do.call(rbind, rows)` | stack the rows into a table |

# %%
rows = []
for n in [3, 10, 30, 100, 1000]:
    s = rng.choice(population, n, replace=False)
    rows.append({"n": n, "sample mean": s.mean(), "error": s.mean() - mu})
by_size = pd.DataFrame(rows)
show_table(by_size)

# %% [markdown]
# **What you see.** Every row gives a different answer and none equals $\mu$.
# The errors *tend* to shrink as $n$ grows, but not in every run: a small sample
# can land close to the truth by luck (run the cell again and watch the rows
# change). One run cannot tell a lucky method from a reliable one. For that we
# must repeat the experiment many times, which is the next section.
#
# %% [markdown]
# **What this cell does.** Plots the error of the sample mean (sample mean
# minus $\mu$) against the sample size, on a log scale. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(by_size.n, by_size.error, "o-", color=COLORS["blue"]); ax.axhline(0, color="black", lw=0.8)
ax.set_xscale("log"); ax.set_xlabel("sample size n"); ax.set_ylabel("sample mean - mu (g)"); ax.set_title("Bigger samples land closer to the truth")
show(fig, "error_by_n")

# %% [markdown]
# **What you see.** Small samples can miss the population mean by a lot, in
# either direction; by $n = 1{,}000$ the error is tiny. Section 6 turns this
# single run into a rule by repeating it many times.
#
# ## 6. The same experiment, run 1,000 times
#
# In real life you do an experiment once. In a simulation you can repeat it as
# often as you like, and see the whole range of answers it could have given. The
# collection of $\bar y$ values from many repeats is the
# **[sampling distribution](../../../glossary.md#sampling-distribution)** of the mean.
#
# **What this cell does.** For each of four sample sizes, it repeats the
# experiment 1,000 times and keeps all 1,000 sample means.
#
# **Inputs:** `population`, sizes 3, 10, 30, 100, `N_REPEATS = 1000`.
# **Output:** a table with, for each $n$, the average of the 1,000 means and
# their standard deviation.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `[f(x) for _ in range(1000)]` | `replicate(1000, f(x))` | run the same expression 1,000 times and collect the results |
# | `means = {}` then `means[n] = ...` | `means <- list()` then `means[[as.character(n)]] <- ...` | a dictionary / named list: store results under a name |
# | `np.std(x, ddof=1)` | `sd(x)` | the sample SD (divides by $n - 1$; F4 explains why) |

# %%
N_REPEATS = 1000
means = {}
for n in [3, 10, 30, 100]:
    means[n] = np.array([rng.choice(population, n, replace=False).mean()
                         for _ in range(N_REPEATS)])
summary = pd.DataFrame({
    "n": list(means),
    "average of the 1000 means": [m.mean() for m in means.values()],
    "SD of the 1000 means": [m.std(ddof=1) for m in means.values()],
    "sigma / sqrt(n)": [sigma / np.sqrt(n) for n in means],
})
show_table(summary)

# %% [markdown]
# **What you see.** Read the columns one at a time; they answer different
# questions.
#
# - **Average of the 1,000 means** is 24 in every row: the sample mean is right
#   *on average*, even with $n = 3$. It has no **[bias](../../../glossary.md#bias)**.
# - **SD of the 1,000 means** shrinks as $n$ grows: bigger samples are more
#   *precise*. This spread has a name, the
#   **[standard error](../../../glossary.md#standard-error)** (SE), and it is what
#   "how much should I trust this number?" means.
# - The last column is the formula for it, which F4 derives:
#
# $$\mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#
# where $\sigma$ is the SD of individual values and $n$ the sample size (eq.
# (0.28)). The simulated and the formula columns agree. Quadrupling $n$ halves
# the SE.
#
# Now look at the four sampling [distributions](../../../glossary.md#distribution) themselves.
#
# **What this cell does.** It draws one histogram of the 1,000 means for each
# sample size, on a shared axis. **Output:** one figure with four panels.

# %%
fig, ax = plt.subplots(1, 4, figsize=(12, 3), sharex=True, sharey=True)
for a, (n, m), c in zip(ax, means.items(), ["red", "orange", "green", "blue"]):
    a.hist(m, bins=np.linspace(19.5, 28.5, 45), color=COLORS[c], alpha=0.8)
    a.axvline(mu, color="black", lw=1.5)
    a.set_title(f"n = {n}: SD of means {m.std(ddof=1):.2f}")
    a.set_xlabel("sample mean (g)")
ax[0].set_ylabel("experiments (of 1000)")
fig.suptitle("1,000 repeats of the same experiment at four sample sizes (black line = mu)", y=1.03)
show(fig, "sampling_distributions")

# %% [markdown]
# **What you see.** All four histograms are centred on $\mu$ (no bias). Their
# width shrinks as $n$ grows (more precision). With $n = 3$, an experiment can
# easily miss by 2 g; with $n = 100$ it almost never misses by more than 0.5 g.
#
# **Bias and precision are separate.** An estimate can be unbiased and useless
# (centred on the truth but very wide), or precise and wrong (narrow but centred
# somewhere else). Problem 1 builds the second case, the dangerous one, because
# precision looks like credibility.
#
# ## 7. The size of the sample matters; the fraction sampled does not
#
# Almost everyone's intuition says a sample of 100 from a small population is
# more trustworthy than 100 from a huge one. Let us test it.
#
# **What this cell does.** It builds a small population (2,000 mice) and a big
# one (2,000,000 mice) with the same mean and SD, draws $n = 100$ from each 600
# times, and compares the spread of the means.
#
# **Inputs:** two populations, `n = 100`, 600 repeats. **Output:** a table with the
# fraction sampled and the SD of the means for each population.

# %%
small_pop = rng.normal(TRUE_MEAN, TRUE_SD, 2_000)
big_pop = rng.normal(TRUE_MEAN, TRUE_SD, 2_000_000)
rows = []
for name, pop in [("small", small_pop), ("big", big_pop)]:
    m = np.array([rng.choice(pop, 100, replace=False).mean() for _ in range(600)])
    rows.append({"population": name, "N": len(pop), "n": 100,
                 "fraction sampled": 100 / len(pop), "SD of the means": m.std(ddof=1)})
fraction = pd.DataFrame(rows)
show_table(fraction, digits=5)

# %% [markdown]
# **What you see.** One population is 1,000 times bigger. A sample of 100 covers
# 5% of the small one and 0.005% of the big one, yet the SD of the means is
# essentially the same (about $\sigma/\sqrt{100} = 0.2$). In theory the small
# population's value is about 2.5% smaller, because sampling 5% of it without
# replacement uses up some of its variability: `stats.md` eq. (0.32) gives the
# correction factor $\sqrt{(N - n)/(N - 1)}$, which is 0.975 for $N = 2{,}000$ and
# 1.000 for $N = 2{,}000{,}000$. With 600 repeats that small difference is lost in
# the simulation noise.
#
# This is why a poll of 1,000 people works about as well for a small country as
# for a huge one, and why "we sequenced 90% of the cells in the sample" is not the
# reassurance it sounds like. What buys precision is $n$, the number of
# **independent** units, and almost nothing else.
#
# %% [markdown]
# **What this cell does.** Draws the 600 sample means from the small (N =
# 2,000) and the big (N = 2,000,000) population as overlaid histograms.
# **Output:** a figure.

# %%
m_small = np.array([rng.choice(small_pop, 100, replace=False).mean() for _ in range(600)])
m_big = np.array([rng.choice(big_pop, 100, replace=False).mean() for _ in range(600)])
fig, ax = plt.subplots(figsize=(6.5, 3.4)); b_ = np.linspace(TRUE_MEAN - 1.5, TRUE_MEAN + 1.5, 40)
ax.hist(m_small, b_, alpha=0.6, color=COLORS["orange"], label="sampling 5% of 2,000")
ax.hist(m_big, b_, alpha=0.6, color=COLORS["blue"], label="sampling 0.005% of 2,000,000")
ax.set_xlabel("mean of a sample of 100"); ax.set_ylabel("repeats"); ax.legend(fontsize=8); ax.set_title("Same n, same spread, whatever the population size")
show(fig, "fraction_sampled")

# %% [markdown]
# **What you see.** The two histograms overlap almost perfectly: precision
# depends on how many units you measure, not on what fraction of the
# population they are.
#
# # Problems
#
# Each problem starts with a figure or table that sets it up. Replace every
# `___` and run the cell. If a blank is left, the cell prints a
# reminder instead of an error. The solution is below each problem, commented
# out; to use it, remove the `# ` at the start of each line.
#
# ## Problem 1: Does a bigger sample fix a biased one?
#
# Suppose your mice are not chosen at random: without meaning to, you pick from
# the heaviest 60% (say, the ones easiest to catch are the biggest). The figure
# shows which part of the population you are sampling from.
#
# **What this cell does.** Finds the weight below which 40% of the population
# lies (the 0.40 [quantile](../../../glossary.md#quantile)) and draws the population histogram in two colours:
# the lighter 40% that this sampling frame never reaches, and the heavier 60%
# it samples from, with the true mean $\mu$ marked. **Output:** a figure.

# %%
cut = np.quantile(population, 0.40)          # 40% of mice are lighter than this
fig, ax = plt.subplots()
ax.hist(population[population <= cut], bins=30, color=COLORS["grey"], alpha=0.5, label="never sampled")
ax.hist(population[population > cut], bins=45, color=COLORS["orange"], alpha=0.8, label="the heaviest 60%: what you sample")
ax.axvline(mu, color=COLORS["red"], lw=2, label=f"mu = {mu:.2f}")
ax.set_xlabel("weight (g)"); ax.set_ylabel("number of mice"); ax.legend()
ax.set_title("A biased sampling frame")
show(fig, "biased_frame")

# %% [markdown]
# **Your task.** Complete the loop so that, for each $n$, it computes the mean of
# a *random* sample of the whole population and of a sample taken only from the
# heaviest 60%.
#
# **Hints.** The heavy mice are `population[population > cut]` in both languages.
# A random sample of size `n` is `rng.choice(x, n, replace=False)`.
#
# **What you should see.** Both columns settle down as $n$ grows, but the biased
# column settles on the wrong number, about 1.3 g too heavy.

# %%
with exercise():
    heavy = population[population > ___]
    rows = []
    for n in [10, 100, 1000, 10000]:
        fair = rng.choice(population, n, replace=False).mean()
        biased = rng.choice(___, n, replace=False).mean()
        rows.append({"n": n, "random sample": fair, "heaviest-60% sample": biased})
    show_table(pd.DataFrame(rows))
    print(f"truth mu = {mu:.3f}")
## SOLUTION (uncomment to check)
# heavy = population[population > cut]
# rows = []
# for n in [10, 100, 1000, 10000]:
#     fair = rng.choice(population, n, replace=False).mean()
#     biased = rng.choice(heavy, n, replace=False).mean()
#     rows.append({"n": n, "random sample": fair, "heaviest-60% sample": biased})
# show_table(pd.DataFrame(rows))
# print(f"truth mu = {mu:.3f}")

# %% [markdown]
# **Explanation.** The random column converges on $\mu$. The biased column
# converges just as tightly, on the wrong number. More data makes a biased
# estimate *more precisely wrong*, and so gives you more confidence in a false
# answer. The sample size fixes **noise**; it does nothing about **bias**. How
# you choose units matters more than how many you choose, which is why
# [randomisation](../../../glossary.md#randomisation) is the most valuable single
# step in an experiment (Topic 1).
#
# ## Problem 2: The median and a typo
#
# Here are 20 weights from the population as a dot plot. Now suppose one of them
# was typed as 240 instead of 24.0 (a misplaced decimal point).
#
# **What this cell does.** Draws a clean random sample of 20 mice from the
# population and marks its mean and median on a dot plot. **Output:** a
# figure; the typo is introduced next.

# %%
clean = rng.choice(population, 20, replace=False)
fig, ax = plt.subplots(figsize=(7.5, 1.8))
ax.plot(clean, np.zeros(20), "o", color=COLORS["blue"])
ax.axvline(clean.mean(), color=COLORS["red"], lw=2, label=f"mean {clean.mean():.2f}")
ax.axvline(np.median(clean), color=COLORS["orange"], lw=2, ls="--", label=f"median {np.median(clean):.2f}")
ax.set_yticks([]); ax.set_xlabel("weight (g)"); ax.legend(loc="upper left", fontsize=8)
ax.set_title("20 clean weights")
show(fig, "clean_sample")

# %% [markdown]
# The **[median](../../../glossary.md#median)** is the middle value after sorting
# (for an even count, the average of the two middle values). Unlike the mean it
# uses only the *order* of the values.
#
# **Your task.** Add the typo (240) to the sample, then compute the mean, median
# and SD of both versions.
#
# **Hints.** Adding a value to the end: `np.append(x, 240.0)`.
# Median: `np.median(x)`. Sample SD: `x.std(ddof=1)`.
#
# **What you should see.** The mean jumps by about 10 g, the SD by much more,
# and the median hardly moves.

# %%
with exercise():
    dirty = np.append(clean, ___)
    table = pd.DataFrame({
        "data": ["clean (n = 20)", "with the typo (n = 21)"],
        "mean": [clean.mean(), dirty.mean()],
        "median": [np.median(clean), ___],
        "SD": [clean.std(ddof=1), dirty.std(ddof=1)],
    })
    show_table(table, digits=2)
## SOLUTION (uncomment to check)
# dirty = np.append(clean, 240.0)
# table = pd.DataFrame({
#     "data": ["clean (n = 20)", "with the typo (n = 21)"],
#     "mean": [clean.mean(), dirty.mean()],
#     "median": [np.median(clean), np.median(dirty)],
#     "SD": [clean.std(ddof=1), dirty.std(ddof=1)],
# })
# show_table(table, digits=2)

# %% [markdown]
# **Explanation.** One wrong value moves the mean by roughly $(240 - 24)/21
# \approx 10$ g, because the mean adds up every value. The median moves by at
# most half a gap between neighbouring values: it is **robust**. The SD moves
# most of all, because it *squares* distances from the mean (F4), so a single
# [outlier](../../../glossary.md#outlier) inflates your uncertainty even more than your estimate.
#
# This is why you always plot data before analysing it (Topic 3). The median is
# not "better" than the mean; it answers a different question (a typical value
# rather than an average).
#
# ## Problem 3: What is the unit?
#
# For each study below, decide what one row of the analysis table should be, and
# so what $n$ is. The table shows the designs; the big numbers are tempting.
#
# **What this cell does.** Builds a small table of five study designs and the
# number of rows each produces in the raw data. **Output:** a table; the
# question is which of these numbers is $n$.

# %%
designs = pd.DataFrame({
    "study": ["A: 6 mice per group, one blood sample each",
              "B: 6 mice per group, 20 cells imaged per mouse",
              "C: 3 flasks per condition, each split into 3 wells",
              "D: 200 patients, one biopsy each, 20,000 genes measured",
              "E: 4 patients, 5,000 single cells sequenced per patient"],
    "rows in the raw data": [6, 120, 9, 200 * 20_000, 20_000],
})
show_table(designs)

# %% [markdown]
# **Your task.** Fill in $n$ (per group or condition, for A to C; in total, for D
# and E): the number of *independent units*.
#
# **Hint.** The unit is what was randomised, or what varies independently.
# Everything measured inside one unit is a sub-sample of it.
#
# **What you should see.** `Correct` printed. If not, the message shows your
# answer next to the expected one.

# %%
with exercise():
    n_units = [___, ___, ___, ___, ___]      # studies A, B, C, D, E
    check(n_units, [6, 6, 3, 200, 4], what="n for A-E")
## SOLUTION (uncomment to check)
# n_units = [6, 6, 3, 200, 4]
# check(n_units, [6, 6, 3, 200, 4], what="n for A-E")

# %% [markdown]
# **Explanation.**
#
# - **A:** 6 mice, one value each: $n = 6$.
# - **B:** 120 cells, but cells share a mouse; average them to 6 mouse values:
#   $n = 6$.
# - **C:** wells are technical replicates of their flask: $n = 3$.
# - **D:** the 20,000 genes are *variables*, not units: $n = 200$, and there are
#   20,000 tests, which is a [multiple testing](../../../glossary.md#multiple-testing)
#   problem (Topic 8).
# - **E:** 20,000 cells from 4 people: $n = 4$. This is the single-cell trap
#   (Topic 21), a [pseudoreplication](../../../glossary.md#pseudoreplication) problem.
#
# In D and E the big number is tempting and in both it is not $n$. They lead to
# different problems with opposite fixes.
#
# ## What to take away
#
# 1. A **unit** is the thing that varies independently. Counting sub-samples as
#    units (pseudoreplication) is the most common fatal error in biology.
# 2. **Greek letters are the truth** ($\mu$, $\sigma$); Latin letters are your
#    estimates ($\bar y$, $s$).
# 3. A sample mean is **unbiased but noisy**: every experiment gives a different
#    answer, and its spread across repeats is the **standard error**,
#    $\sigma/\sqrt{n}$.
# 4. A larger $n$ reduces **noise**. It does nothing about **bias**.
# 5. What matters is the **size** of the sample, not the fraction of the
#    population it covers.
#
# **Next:** [F2 Probability basics](F2_probability_basics.ipynb) turns
# "how often" into numbers you can calculate with.
