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

# %% [markdown]
# ## Where we start
#
# A lab weighs 8 mice. What it wants to know is not the weight of those 8 mice,
# but the weight of mice of that strain in general. The 8 mice are the
# **sample**. All the mice the lab cares about are the **population**. The
# whole of statistics is about that gap: how much can a few measurements tell
# you about everything you did not measure?
#
# In real research you never see the population. In this notebook we cheat:
# we make up a population on the computer, so we know the true answer, and
# then we take samples from it and watch how close they get. Almost every
# later module repeats this trick.
#
# Along the way you learn the first pieces of Python: how to store a value
# under a name, what kinds of values there are, and how to repeat a step.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a [variable](../../../glossary.md#variable), a [unit](../../../glossary.md#unit), and what $n$ counts | names, values and types (`int`, `float`, `str`, `bool`) |
# | the types of variable and what arithmetic each allows | lists, numpy arrays, and a table (`pd.DataFrame`) |
# | [population](../../../glossary.md#population) vs [sample](../../../glossary.md#sample); [parameter](../../../glossary.md#parameter) vs [statistic](../../../glossary.md#statistic) | random numbers (`rng.normal`, `rng.choice`) |
# | [bias](../../../glossary.md#bias) vs precision; why the sample *size*, not the *fraction*, matters | `for` loops: repeating a step |
# | many cells from one mouse are still one mouse (a SuperPlot) | your first figures with matplotlib |

# %% [markdown]
# ## How to use this notebook
#
# Read it top to bottom; every result is already shown. To run a code cell,
# click it and press **Shift+Enter**. Each code cell has a short note above it
# (what it does) and below it (what you see). Figures are also saved to
# `results/python/F1_variables_populations_samples/`.
#
# The **problems** at the end have blanks, `___`. Replace each blank with the
# right code and run the cell. The worked solution is in the comment under it.

# %% [markdown]
# ## 0. Setup
#
# Python on its own knows only basic arithmetic and text. Extra tools come in
# **packages**: collections of ready-made functions that someone else wrote.
# You load a package with `import`. The word after `as` is a short nickname,
# and from then on every tool from that package is written with the nickname
# in front, so you can always see where it comes from: `np.mean` is the
# `mean` function from numpy.
#
# | Line | What it loads |
# |---|---|
# | `import numpy as np` | **numpy**: lists of numbers ("arrays"), maths, random numbers |
# | `import pandas as pd` | **pandas**: tables with named columns |
# | `import matplotlib.pyplot as plt` | **matplotlib**: figures |
# | `import course` | this course's small helper file, `statsPy/course.py`: `course.show()` displays and saves a figure |
#
# The first lines of the cell find the course folder, so that Python can find
# `course.py` wherever you run the notebook from. You do not need to follow
# them yet; Foundations 4 explains how Python finds files.
#
# The last line makes the **random number generator** `rng`. The number in
# brackets is the **seed**. With the same seed you get the same "random"
# numbers every time you run the notebook, so the text and the results always
# agree. Change the seed and every number changes, but every conclusion stays
# the same.

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "stats.md").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
import course                       # course helpers: course.show(), course.check()
from course import ___, exercise    # the blank and the problem wrapper

course.setup("F1_variables_populations_samples")
rng = np.random.default_rng(1)      # random numbers, seed 1

# %% [markdown]
# ## 1. A name for a value
#
# Before we can measure anything we need somewhere to put the measurement. In
# Python you store a value under a **name** with `=`. The name is on the left,
# the value on the right. This is called an **assignment**. Read
# `weight = 23.4` as "weight is now 23.4", not as an equation.
#
# Every value has a **type**, and the type decides what you can do with it.
# Four types cover almost everything in this course:
#
# | Python type | Example | In statistics this is... |
# |---|---|---|
# | `int` (integer) | `8` | a count: number of mice, number of reads |
# | `float` (decimal number) | `23.4` | a measurement: weight, expression level |
# | `str` (string, text) | `"drug"` | a label: group, [genotype](../../../glossary.md#genotype), tissue |
# | `bool` (True or False) | `True` | a yes/no answer: responded, mutated |
#
# The built-in function `type()` tells you the type of any value, and
# `print()` writes values out.

# %%
n_mice = 8                  # int: a whole number
weight = 23.4               # float: a number with a decimal point
group = "drug"              # str: text goes inside quotes
responded = True            # bool: True or False (capital letter)

print(n_mice, type(n_mice))
print(weight, type(weight))
print(group, type(group))
print(responded, type(responded))

# %% [markdown]
# **What you see.** Each value with its type. This matters more than it looks.
# The type of a value in Python mirrors the type of a variable in statistics,
# and Section 3 shows that the type decides which summaries make sense.
#
# Arithmetic works on numbers as you would expect. `**` multiplies a number
# by itself: `weight ** 2` is `weight * weight`.

# %%
total_weight = weight * n_mice      # multiply
print("total weight:", total_weight)
print("weight squared:", weight ** 2)
print("half the mice:", n_mice / 2)   # dividing two ints gives a float

# %% [markdown]
# ## 2. Many values: lists and arrays
#
# One weight is not data. To study variation we need many values together. A
# **list** holds several values in order, inside square brackets. A numpy
# **array** is a list of numbers that can do maths on every element at once,
# which is what we want for measurements.
#
# The first summary anyone computes is the **[mean](../../../glossary.md#mean)**.
# For $n$ values $y_1, \dots, y_n$ it is
#
# $$\bar y = \frac{1}{n}\sum_{i=1}^{n} y_i$$
#
# where $\bar y$ ("y-bar") is the mean, $y_i$ is the value of unit $i$, and
# $\sum_{i=1}^{n}$ means "add up the values for $i = 1$ to $n$". So: add them
# all up and divide by how many there are.
#
# | Python | Meaning |
# |---|---|
# | `[23.4, 25.1]` | a list of two values |
# | `np.array(list)` | turn a list of numbers into a numpy array |
# | `len(x)` | how many values are in `x` |
# | `round(x, 3)` | round to 3 decimal places |
# | `np.sum(x)`, `np.mean(x)` | the total, and the mean |
# | `x[0]` | the first value (Python counts from 0) |

# %%
weights = np.array([23.4, 25.1, 22.8, 24.9, 26.2, 23.7, 21.9, 24.4])

print("all weights:   ", weights)
print("first weight:  ", weights[0])
print("number of mice:", len(weights))
print("sum by hand / n:", round(np.sum(weights) / len(weights), 3))
print("np.mean:        ", round(np.mean(weights), 3))
print("in kilograms:  ", weights / 1000)     # maths on every value at once

# %% [markdown]
# **What you see.** The mean computed from the formula (sum divided by $n$)
# and the mean from `np.mean` are the same number. Dividing the whole array by
# 1000 divided every element: that is what makes arrays useful.

# %% [markdown]
# ## 3. A table: one row per unit, one column per variable
#
# Real data has more than one measurement per mouse. We keep them together in
# a **table**: **one row per unit** (here, a mouse) and **one column per
# variable** (something measured or recorded). Almost every biological dataset
# can be laid out this way. In pandas a table is a `DataFrame`, built from
# named columns.
#
# Instead of typing values, we now let the random number generator invent
# them.
#
# | Python | Meaning |
# |---|---|
# | `rng.normal(24, 2, 8)` | 8 random numbers from a bell curve with mean 24 and spread 2 |
# | `rng.integers(0, 2, 8)` | 8 random whole numbers, each 0 or 1 |
# | `rng.choice(["I", "II", "III"], 8)` | pick 8 labels at random from the list |
# | `["control"] * 4` | a list with "control" repeated 4 times; `+` joins two lists |
# | `np.round(x, 1)` | round to 1 decimal place |
# | `pd.DataFrame({"a": ..., "b": ...})` | a table with columns named `a` and `b` |

# %%
mouse_ids = ["m1", "m2", "m3", "m4", "m5", "m6", "m7", "m8"]
treatment = ["control"] * 4 + ["drug"] * 4
weight_g = np.round(rng.normal(24, 2, n_mice), 1)
marker = np.round(rng.normal(12, 1.5, n_mice), 1)
responded = rng.integers(0, 2, n_mice)               # 0 = no, 1 = yes
grade = rng.choice(["I", "II", "III"], n_mice)

mice = pd.DataFrame({
    "mouse": mouse_ids,
    "treatment": treatment,
    "weight_g": weight_g,
    "marker": marker,
    "responded": responded,
    "grade": grade,
})
course.show_table(mice)

# %% [markdown]
# **What you see.** Eight rows, one per mouse. The unit is the mouse, so the
# sample size is $n = 8$.
#
# Deciding what the unit is turns out to be one of the most important
# decisions in an experiment. We come back to it in Section 8 with a picture.

# %% [markdown]
# ## 4. The type of a variable decides what arithmetic makes sense
#
# Look at the columns again. Each one holds a different type of variable, and
# the type decides which summaries mean something:
#
# | Column | Type | Average it? | Why |
# |---|---|---|---|
# | `weight_g`, `marker` | [continuous](../../../glossary.md#continuous-variable) | yes | any value in a range; differences mean something |
# | `responded` | [binary](../../../glossary.md#binary-variable) | yes | coded 0/1, so the mean is the proportion of 1s |
# | `grade` | [ordinal](../../../glossary.md#ordinal-variable) | careful | ordered, but is III minus II the same step as II minus I? |
# | `treatment` | [categorical](../../../glossary.md#categorical-variable) | no | labels, not amounts |
#
# The binary row follows from the formula for the mean. If every $y_i$ is 0
# or 1, the sum $\sum y_i$ just counts the 1s, so $\bar y$ is the
# **proportion** of 1s (eqs. (0.1) and (0.2) in `stats.md`).
#
# | Python | Meaning |
# |---|---|
# | `mice["responded"]` | one column of the table |
# | `x.mean()`, `x.sum()` | the mean and the total of a column |
# | `x.value_counts()` | how many times each value appears |
# | `f"text {x:.3f}"` | text with the value of `x` written in, rounded to 3 decimals |

# %%
responded = mice["responded"]
print(f"mean of responded     = {responded.mean():.3f}")
print(f"number of 1s / n_mice = {responded.sum()} / {n_mice} = {responded.sum() / n_mice:.3f}")
print()
print("how many mice in each grade:")
print(mice["grade"].value_counts().sort_index())

# %% [markdown]
# **What you see.** The two numbers are the same: the mean of a 0/1 variable
# *is* a proportion. That small fact lets yes/no [outcomes](../../../glossary.md#outcome)
# use the same tools as measurements ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13).
#
# The categorical case is where software can mislead you. If `treatment` had
# been coded 1 and 2 instead of "control" and "drug", Python would happily
# report an "average treatment" of 1.5 and never warn you.
#
# Each type also has its own picture. Continuous values go in a
# [histogram](../../../glossary.md#histogram): the range is cut into intervals
# (bins) and each bar shows how many values fall in one interval. Labels go in
# a bar chart of counts. Here are the four types side by side.
#
# | Python | Meaning |
# |---|---|
# | `fig, axes = plt.subplots(1, 4)` | a figure (`fig`) with 1 row of 4 panels (`axes[0]` to `axes[3]`) |
# | `axes[0].hist(x, bins=...)` | a histogram in the first panel |
# | `axes[1].bar(labels, heights)` | bars of the given heights |
# | `axes[0].set_title("...")` | a title for one panel |
# | `course.show(fig, "name")` | display the figure and save it as `name.png` |

# %%
fig, axes = plt.subplots(1, 4, figsize=(12, 3))

axes[0].hist(mice["weight_g"], bins=np.arange(18, 31, 1), color="#2166ac")
axes[0].set_title("weight_g: continuous")
axes[0].set_xlabel("grams")

response_counts = mice["responded"].value_counts().reindex([0, 1], fill_value=0)
axes[1].bar(["0 = no", "1 = yes"], response_counts.values, color="#1b7837")
axes[1].set_title("responded: binary")

grade_counts = mice["grade"].value_counts().reindex(["I", "II", "III"], fill_value=0)
axes[2].bar(grade_counts.index, grade_counts.values, color="#b2182b")
axes[2].set_title("grade: ordinal (ordered)")

treatment_counts = mice["treatment"].value_counts()
axes[3].bar(treatment_counts.index, treatment_counts.values, color="#762a83")
axes[3].set_title("treatment: categorical")

for ax in axes:
    ax.set_ylabel("number of mice")
course.show(fig, "variable_types")

# %% [markdown]
# **What you see.** With only 8 mice every panel is rough; that is what small
# samples look like. Only the first panel has numbers along the bottom. The
# other three count labels.
#
# The line `for ax in axes:` is a **loop**: it runs the indented line once for
# each panel. Loops are how we will repeat whole experiments below.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.1", "0.2")

# %% [markdown]
# ## 5. Inventing a population
#
# So far we have 8 mice. The lab's real question is about all mice of the
# strain, the **population**. A number that describes the whole population is
# a **parameter**. The two we use most are the population mean and the
# population [standard deviation](../../../glossary.md#standard-deviation):
#
# $$\mu = \frac{1}{N}\sum_{j=1}^{N} y_j, \qquad \sigma = \sqrt{\frac{1}{N}\sum_{j=1}^{N} (y_j - \mu)^2}$$
#
# where $N$ is the number of units in the population, $y_j$ the value of unit
# $j$, $\mu$ ("mu") the population mean and $\sigma$ ("sigma") the population
# standard deviation. $\sigma$ is the typical distance of a value from $\mu$:
# square each distance, average the squares, take the square root.
#
# A useful rule for reading formulas: **Greek letters are the truth**. They
# are fixed numbers, and in real life you never know them.
#
# Here we make a population of 100,000 mouse weights with true mean 24 g and
# true SD 2 g. Names written in CAPITALS are a convention for "settings that
# do not change".

# %%
POPULATION_SIZE = 100_000           # Python allows _ as a thousands separator
TRUE_MEAN = 24.0
TRUE_SD = 2.0

population = rng.normal(TRUE_MEAN, TRUE_SD, POPULATION_SIZE)
mu = np.mean(population)
sigma = np.std(population)          # np.std divides by N: the population formula

print(f"population size N = {len(population):,}")
print(f"mu    = {mu:.4f}  (the true mean)")
print(f"sigma = {sigma:.4f}  (the true SD)")

# %% [markdown]
# **What you see.** $\mu$ and $\sigma$ are almost exactly 24 and 2 (not
# exactly, because the 100,000 values are themselves random). From now on
# these two numbers are *the truth*. Everything below asks how well a small
# sample can find them.
#
# Before trusting any summary, look at all the values. This histogram uses
# the same `hist` call as before, plus a vertical line at $\mu$ (`axvline`)
# and an arrow one SD wide (`annotate`).

# %%
fig, ax = plt.subplots()
ax.hist(population, bins=60, color="#bdbdbd")
ax.axvline(mu, color="#b2182b", linewidth=2, label=f"true mean mu = {mu:.2f}")

arrow_height = ax.get_ylim()[1] * 0.55
ax.annotate("", xy=(mu + sigma, arrow_height), xytext=(mu, arrow_height),
            arrowprops={"arrowstyle": "<->", "color": "#b2182b"})
ax.text(mu + sigma + 0.2, arrow_height, f"sigma = {sigma:.2f} g",
        va="center", color="#b2182b")

ax.set_xlabel("weight (g)")
ax.set_ylabel("number of mice")
ax.set_title("The population: 100,000 mice")
ax.legend()
course.show(fig, "population")

# %% [markdown]
# **What you see.** A symmetric bell shape centred on $\mu = 24$ g. Most mice
# weigh within one $\sigma$ of the mean (22 to 26 g), and very few weigh more
# than 30 g. This shape is the
# [normal distribution](../../../glossary.md#normal-distribution), which F3
# introduces properly.

# %% [markdown]
# ## 6. One sample: a noisy glimpse of the truth
#
# Now we play the lab. A real experiment does not see the population; it
# measures a **sample**, a few units drawn from it. A number computed from the
# sample is a **statistic**, and it [estimates](../../../glossary.md#estimate)
# the matching parameter: the sample mean $\bar y$ estimates $\mu$. The
# partner rule to the one above: **Latin letters are your estimates**. You
# know them, but they change from experiment to experiment.
#
# `rng.choice(population, 10, replace=False)` picks 10 different mice at
# random (`replace=False` means no mouse can be picked twice).

# %%
sample_10 = rng.choice(population, 10, replace=False)
ybar = np.mean(sample_10)

print("the 10 weights:", np.round(sample_10, 1))
print(f"sample mean ybar = {ybar:.3f}")
print(f"error ybar - mu  = {ybar - mu:+.3f}")

# %% [markdown]
# **What you see.** $\bar y$ is close to 24 but not equal to it. The error is
# not a mistake. It is what sampling does: a different 10 mice give a
# different mean. The figure puts the 10 mice on top of the population.
# `density=True` rescales the histogram so its area is 1, which lets us draw
# the 10 points on the same picture.

# %%
fig, ax = plt.subplots()
ax.hist(population, bins=60, color="#bdbdbd", density=True)
ax.set_ylim(0, ax.get_ylim()[1] * 1.4)          # room for the legend
ax.plot(sample_10, np.full(10, 0.01), "o", color="#2166ac", markersize=8,
        label="one sample, n = 10")
ax.axvline(mu, color="#b2182b", linewidth=2, label=f"mu = {mu:.2f} (truth)")
ax.axvline(ybar, color="#2166ac", linewidth=2, linestyle="--",
           label=f"ybar = {ybar:.2f} (estimate)")
ax.set_xlabel("weight (g)")
ax.set_ylabel("density")
ax.set_yticks([])
ax.set_title("One sample is a noisy glimpse of the population")
ax.legend()
course.show(fig, "one_sample")

# %% [markdown]
# ## 7. Repeating a step with a loop
#
# One sample gave one answer. The obvious next question: would a bigger
# sample give a better answer? To find out we need to run the same steps for
# several sample sizes. Typing them out five times would work, but a **loop**
# does it for us.
#
# ```python
# for n in [3, 10, 30]:
#     ...indented lines...
# ```
#
# runs the indented lines three times: once with `n = 3`, once with `n = 10`,
# once with `n = 30`. Inside the loop we add one row of results to a list with
# `.append()`. Each row is a **dictionary**, `{"name": value, ...}`, which
# pairs each column name with its value. At the end, `pd.DataFrame(rows)`
# stacks the rows into a table.

# %%
rows = []
for n in [3, 10, 30, 100, 1000]:
    sample = rng.choice(population, n, replace=False)
    sample_mean = np.mean(sample)
    rows.append({"n": n, "sample mean": sample_mean, "error": sample_mean - mu})

by_size = pd.DataFrame(rows)
course.show_table(by_size)

# %% [markdown]
# **What you see.** Every row gives a different answer and none equals $\mu$.
# The errors *tend* to shrink as $n$ grows, but not in every row: a small
# sample can land close to the truth by luck. A single run cannot tell a lucky
# method from a reliable one.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(by_size["n"], by_size["error"], "o-", color="#2166ac")
ax.axhline(0, color="black", linewidth=0.8)
ax.set_xscale("log")
ax.set_xlabel("sample size n (log scale)")
ax.set_ylabel("sample mean - mu (g)")
ax.set_title("One run at each size: errors tend to shrink")
course.show(fig, "error_by_n")

# %% [markdown]
# To tell luck from reliability we must repeat the whole experiment many
# times at each size. That needs a loop inside a loop: the outer loop runs
# over sample sizes, the inner loop repeats the experiment 1,000 times.
#
# The collection of 1,000 sample means at one size is the
# **[sampling distribution](../../../glossary.md#sampling-distribution)** of the
# mean. It shows every answer the experiment could have given, and how often.
#
# `means_by_size` is a dictionary: `means_by_size[10]` will hold the 1,000
# means for $n = 10$. `range(1000)` counts 0, 1, ..., 999; we do not need the
# count itself, so the loop variable is called `_` ("unused").

# %%
N_REPEATS = 1000
means_by_size = {}

for n in [3, 10, 30, 100]:
    means = []
    for _ in range(N_REPEATS):
        sample = rng.choice(population, n, replace=False)
        means.append(np.mean(sample))
    means_by_size[n] = np.array(means)

rows = []
for n, means in means_by_size.items():
    rows.append({"n": n,
                 "average of the 1000 means": np.mean(means),
                 "SD of the 1000 means": np.std(means, ddof=1),
                 "sigma / sqrt(n)": sigma / np.sqrt(n)})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Read the columns one at a time; they answer different
# questions.
#
# - **Average of the 1,000 means** is 24 in every row. The sample mean is
#   right *on average*, even with $n = 3$. It has no **bias**.
# - **SD of the 1,000 means** shrinks as $n$ grows. Bigger samples are more
#   *precise*. This spread has a name, the
#   **[standard error](../../../glossary.md#standard-error)** (SE). It is the
#   answer to "how much should I trust this number?"
# - The last column is a formula for it, which F4 derives:
#
# $$\mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#
# where $\sigma$ is the SD of single values and $n$ the sample size
# (`stats.md` eq. (0.28)). The simulated column and the formula agree. Because
# of the square root, four times as many mice only halves the SE.
#
# (`np.std(means, ddof=1)` divides by $n - 1$ instead of $n$; F4 explains why.)
#
# The four sampling [distributions](../../../glossary.md#distribution) side by side make this visible. The loop
# below uses `zip`, which walks through two lists in step: the panels and the
# sample sizes.

# %%
fig, axes = plt.subplots(1, 4, figsize=(12, 3), sharex=True, sharey=True)
colours = ["#b2182b", "#e08214", "#1b7837", "#2166ac"]
bins = np.linspace(19.5, 28.5, 45)

for ax, n, colour in zip(axes, means_by_size, colours):
    means = means_by_size[n]
    ax.hist(means, bins=bins, color=colour)
    ax.axvline(mu, color="black", linewidth=1.5)
    ax.set_title(f"n = {n}: SD of means {np.std(means, ddof=1):.2f}")
    ax.set_xlabel("sample mean (g)")
axes[0].set_ylabel("experiments (of 1000)")
fig.suptitle("1,000 repeats of the same experiment at four sample sizes (black line = mu)", y=1.03)
course.show(fig, "sampling_distributions")

# %% [markdown]
# **What you see.** All four histograms are centred on $\mu$ (no bias), and
# they get narrower as $n$ grows (more precision). With $n = 3$ an experiment
# can easily miss by 2 g; with $n = 100$ it almost never misses by more than
# 0.5 g.
#
# **Bias and precision are different things.** An estimate can be unbiased
# but useless (centred on the truth, very wide), or precise but wrong (narrow,
# centred somewhere else). Problem 1 builds the second case. It is the
# dangerous one, because a narrow answer looks trustworthy.

# %%
# Watch the sampling distribution build up, one experiment at a time.
course.show_animation("sampling_distribution")

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.28")

# %% [markdown]
# ## 8. What is $n$? One mouse, many cells
#
# The SE formula says precision grows with $n$. That makes it tempting to make
# $n$ large cheaply: image 20 cells from each mouse and count 160 cells
# instead of 8 mice. Does that buy precision?
#
# Cells from the same mouse share that mouse's genes, diet and cage. They are
# more alike than cells from different mice, so they are not independent
# copies of the experiment. The unit that varies independently, the one the
# treatment was given to, is the mouse. Counting the 160 cells as 160
# [independent observations](../../../glossary.md#independence-of-observations) is called
# [pseudoreplication](../../../glossary.md#pseudoreplication), and it is one of
# the most common errors in published biology.
#
# A **SuperPlot** (Lord et al. 2020) makes the problem visible. It shows every
# cell as a small dot, coloured by the mouse it came from, and puts each
# mouse's average on top as a large dot. You see both levels at once: the
# cells, and the mice they belong to.
#
# The cell below simulates the experiment: each mouse has its own true level
# (mice differ, SD 1.5), and each cell varies around its mouse's level (SD 1).
# There is no drug effect at all. `np.repeat(x, 20)` repeats each value 20
# times; `np.tile(x, 4)` repeats the whole list 4 times.

# %%
CELLS_PER_MOUSE = 20
mouse_level = rng.normal(10, 1.5, n_mice)            # each mouse's own true level
cell_mouse = np.repeat(np.arange(n_mice), CELLS_PER_MOUSE)
cell_value = mouse_level[cell_mouse] + rng.normal(0, 1, n_mice * CELLS_PER_MOUSE)
cell_group = np.repeat(np.array(treatment), CELLS_PER_MOUSE)

cells = pd.DataFrame({"mouse": cell_mouse, "group": cell_group, "value": cell_value})
mouse_means = cells.groupby("mouse").agg(group=("group", "first"), value=("value", "mean"))

print("rows in the cell table: ", len(cells))
print("rows in the mouse table:", len(mouse_means))
course.show_table(mouse_means)

# %% [markdown]
# `cells.groupby("mouse")` splits the cell table into one piece per mouse, and
# `.agg(...)` reduces each piece to one row: its group and its mean value. The
# result is the table we should analyse, with one row per unit.
#
# Now the SuperPlot. Small points are cells (spread sideways a little so they
# do not sit on top of each other); large outlined points are the mouse
# averages.

# %%
mouse_colours = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                 "#66a61e", "#e6ab02", "#a6761d", "#666666"]
group_position = {"control": 0, "drug": 1}

fig, ax = plt.subplots(figsize=(5.5, 4))
for mouse in range(n_mice):
    one_mouse = cells[cells["mouse"] == mouse]
    x_centre = group_position[one_mouse["group"].iloc[0]]
    x_jitter = x_centre + rng.uniform(-0.25, 0.25, len(one_mouse))
    ax.scatter(x_jitter, one_mouse["value"], s=10, alpha=0.5, color=mouse_colours[mouse])
    ax.scatter(x_centre + (mouse % 4 - 1.5) * 0.08, mouse_means.loc[mouse, "value"],
               s=120, color=mouse_colours[mouse], edgecolor="black", zorder=3)
ax.set_xticks([0, 1], ["control", "drug"])
ax.set_ylabel("marker level")
ax.set_title("SuperPlot: 160 cells, but only 8 mice")
course.show(fig, "superplot")

# %% [markdown]
# **What you see.** The cells of each mouse form a cloud around their own
# mouse's level. The clouds of different mice sit at different heights. That
# is the point: the variation that decides whether the drug did anything is
# the variation *between mice*, and there are only 4 mice per group. 160 cells
# make the plot look crowded with evidence, but the evidence is 8 large dots.

# %% [markdown]
# ## 9. The size of the sample matters; the fraction sampled does not
#
# Having settled what $n$ counts, one more surprise about it. Almost
# everyone's intuition says that 100 mice from a small colony tell you more
# than 100 mice from a huge one, because you have seen a bigger share. Let us
# test that with the same loop pattern as in Section 7.
#
# Below, a small population (2,000 mice) and a big one (2,000,000) have the
# same mean and SD. From each we draw $n = 100$ mice, 600 times.

# %%
small_population = rng.normal(TRUE_MEAN, TRUE_SD, 2_000)
big_population = rng.normal(TRUE_MEAN, TRUE_SD, 2_000_000)

means_small = []
means_big = []
for _ in range(600):
    means_small.append(np.mean(rng.choice(small_population, 100, replace=False)))
    means_big.append(np.mean(rng.choice(big_population, 100, replace=False)))

fraction = pd.DataFrame({
    "population": ["small", "big"],
    "N": [len(small_population), len(big_population)],
    "fraction sampled": [100 / len(small_population), 100 / len(big_population)],
    "SD of the 600 means": [np.std(means_small, ddof=1), np.std(means_big, ddof=1)],
})
course.show_table(fraction, digits=5)

# %% [markdown]
# **What you see.** One population is 1,000 times bigger. A sample of 100
# covers 5% of the small one and 0.005% of the big one, yet the spread of the
# means is about the same in both: close to $\sigma/\sqrt{100} = 0.2$.
#
# In theory the small population's spread is slightly smaller, because
# sampling 5% of it without replacement uses up a little of its variation.
# `stats.md` eq. (0.32) gives the correction factor $\sqrt{(N - n)/(N - 1)}$,
# which is 0.975 for $N = 2{,}000$ and 1.000 for $N = 2{,}000{,}000$. With 600
# repeats that 2.5% difference is lost in the simulation noise.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.4))
bins = np.linspace(TRUE_MEAN - 1.5, TRUE_MEAN + 1.5, 40)
ax.hist(means_small, bins=bins, alpha=0.6, color="#e08214", label="sampling 5% of 2,000")
ax.hist(means_big, bins=bins, alpha=0.6, color="#2166ac", label="sampling 0.005% of 2,000,000")
ax.set_xlabel("mean of a sample of 100")
ax.set_ylabel("repeats")
ax.legend(fontsize=8)
ax.set_title("Same n, same spread, whatever the population size")
course.show(fig, "fraction_sampled")

# %% [markdown]
# **What you see.** The two histograms overlap almost perfectly. Precision
# depends on how many independent units you measure, not on what share of the
# population they are. This is why a poll of 1,000 people works about as well
# in a small country as in a huge one.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.32")

# %% [markdown]
# ## 10. Looking back: we kept repeating ourselves
#
# Count how often this notebook did the same three things: pick a random
# sample, compute its mean, store the result. Section 6 did it once, Section 7
# did it in two loops, Section 9 did it again. Each time we retyped the lines
# and changed a number or two. That is how mistakes creep in.
#
# The fix is to write those lines once, give them a name, and call the name
# whenever we need them. That is a **function**, and it is where
# [F2](F2_probability_basics.ipynb) starts.
#
# # Problems
#
# Each problem starts with a figure or table that sets it up. Replace every
# `___` and run the cell. If a blank is left, the cell prints a reminder
# instead of an error. The solution is below each problem, commented out; to
# use it, delete the `# ` at the start of each line.

# %% [markdown]
# ## Problem 1: Does a bigger sample fix a biased one?
#
# Suppose your mice are not chosen at random. Without meaning to, you always
# pick from the heaviest 60%, because the big mice are the easiest to catch.
# The figure shows which part of the population you are sampling from.
#
# `np.quantile(population, 0.40)` is the weight below which 40% of the
# population lies (the 0.40 [quantile](../../../glossary.md#quantile)).
# `population[population > cut]` keeps only the values above it: the
# condition `population > cut` gives one True or False per mouse, and the
# square brackets keep the True ones.

# %%
cut = np.quantile(population, 0.40)
light_mice = population[population <= cut]
heavy_mice = population[population > cut]

fig, ax = plt.subplots()
ax.hist(light_mice, bins=30, color="#bdbdbd", label="never sampled")
ax.hist(heavy_mice, bins=45, color="#e08214", label="the heaviest 60%: what you sample")
ax.axvline(mu, color="#b2182b", linewidth=2, label=f"mu = {mu:.2f}")
ax.set_xlabel("weight (g)")
ax.set_ylabel("number of mice")
ax.set_title("A biased sampling frame")
ax.legend()
course.show(fig, "biased_frame")

# %% [markdown]
# **Your task.** Complete the loop so that, for each $n$, it computes the mean
# of a *random* sample of the whole population and of a sample taken only
# from the heaviest 60%.
#
# **Hint.** A random sample of size `n` from an array `x` is
# `rng.choice(x, n, replace=False)`.
#
# **What you should see.** Both columns settle down as $n$ grows, but the
# biased column settles on the wrong number, about 1.3 g too heavy.

# %%
with exercise():
    rows = []
    for n in [10, 100, 1000, 10000]:
        fair_mean = np.mean(rng.choice(population, n, replace=False))
        biased_mean = np.mean(rng.choice(___, n, replace=False))
        rows.append({"n": n, "random sample": fair_mean, "heaviest-60% sample": biased_mean})
    course.show_table(pd.DataFrame(rows))
    print(f"truth mu = {mu:.3f}")
## SOLUTION (uncomment to check)
# rows = []
# for n in [10, 100, 1000, 10000]:
#     fair_mean = np.mean(rng.choice(population, n, replace=False))
#     biased_mean = np.mean(rng.choice(heavy_mice, n, replace=False))
#     rows.append({"n": n, "random sample": fair_mean, "heaviest-60% sample": biased_mean})
# course.show_table(pd.DataFrame(rows))
# print(f"truth mu = {mu:.3f}")

# %% [markdown]
# **Explanation.** The random column closes in on $\mu$. The biased column
# closes in just as tightly, on the wrong number. More data makes a biased
# estimate *more precisely wrong*, which gives you more confidence in a false
# answer. Sample size fixes **noise**; it does nothing about **bias**. How you
# choose units matters more than how many you choose. That is why
# [randomisation](../../../glossary.md#randomisation) is the most valuable
# single step in an experiment (Topic 1).

# %% [markdown]
# ## Problem 2: The median and a typo
#
# Here are 20 weights from the population as a dot plot. Now suppose one of
# them was typed as 240 instead of 24.0, a misplaced decimal point.
#
# The **[median](../../../glossary.md#median)** is the middle value after
# sorting (for an even count, the average of the two middle values). Unlike
# the mean, it uses only the *order* of the values.

# %%
clean = rng.choice(population, 20, replace=False)

fig, ax = plt.subplots(figsize=(7.5, 1.8))
ax.plot(clean, np.zeros(20), "o", color="#2166ac")
ax.axvline(np.mean(clean), color="#b2182b", linewidth=2, label=f"mean {np.mean(clean):.2f}")
ax.axvline(np.median(clean), color="#e08214", linewidth=2, linestyle="--",
           label=f"median {np.median(clean):.2f}")
ax.set_yticks([])
ax.set_xlabel("weight (g)")
ax.legend(loc="upper left", fontsize=8)
ax.set_title("20 clean weights")
course.show(fig, "clean_sample")

# %% [markdown]
# **Your task.** Add the typo (240) to the sample, then compute the mean,
# median and SD of both versions.
#
# **Hints.** `np.append(x, 240.0)` returns `x` with 240.0 added at the end.
# The median is `np.median(x)`. The sample SD is `np.std(x, ddof=1)`.
#
# **What you should see.** The mean jumps by about 10 g, the SD by much more,
# and the median hardly moves.

# %%
with exercise():
    dirty = np.append(clean, ___)
    table = pd.DataFrame({
        "data": ["clean (n = 20)", "with the typo (n = 21)"],
        "mean": [np.mean(clean), np.mean(dirty)],
        "median": [np.median(clean), ___],
        "SD": [np.std(clean, ddof=1), np.std(dirty, ddof=1)],
    })
    course.show_table(table, digits=2)
## SOLUTION (uncomment to check)
# dirty = np.append(clean, 240.0)
# table = pd.DataFrame({
#     "data": ["clean (n = 20)", "with the typo (n = 21)"],
#     "mean": [np.mean(clean), np.mean(dirty)],
#     "median": [np.median(clean), np.median(dirty)],
#     "SD": [np.std(clean, ddof=1), np.std(dirty, ddof=1)],
# })
# course.show_table(table, digits=2)

# %% [markdown]
# **Explanation.** One wrong value moves the mean by roughly
# $(240 - 24)/21 \approx 10$ g, because the mean adds up every value. The
# median moves by at most half the gap between two neighbouring values: it is
# **robust** to the typo. The SD moves most of all, because it *squares*
# distances from the mean, so a single
# [outlier](../../../glossary.md#outlier) inflates the spread even more than
# the mean.
#
# This is why you always plot data before analysing it (Topic 3). The median
# is not "better" than the mean; it answers a different question (a typical
# value rather than an average).

# %% [markdown]
# ## Problem 3: What is the unit?
#
# For each study below, decide what one row of the analysis table should be,
# and so what $n$ is. The big numbers are tempting.

# %%
designs = pd.DataFrame({
    "study": ["A: 6 mice per group, one blood sample each",
              "B: 6 mice per group, 20 cells imaged per mouse",
              "C: 3 flasks per condition, each split into 3 wells",
              "D: 200 patients, one biopsy each, 20,000 genes measured",
              "E: 4 patients, 5,000 single cells sequenced per patient"],
    "rows in the raw data": [6, 120, 9, 200 * 20_000, 20_000],
})
course.show_table(designs)

# %% [markdown]
# **Your task.** Fill in $n$, the number of *independent units*: per group or
# condition for A to C, in total for D and E.
#
# **Hint.** The unit is what was randomised, or what varies independently.
# Everything measured inside one unit is a sub-sample of it, like the cells in
# the SuperPlot.
#
# **What you should see.** `Correct` printed. If not, the message shows your
# answer next to the expected one.

# %%
with exercise():
    n_units = [___, ___, ___, ___, ___]      # studies A, B, C, D, E
    course.check(n_units, [6, 6, 3, 200, 4], what="n for A-E")
## SOLUTION (uncomment to check)
# n_units = [6, 6, 3, 200, 4]
# course.check(n_units, [6, 6, 3, 200, 4], what="n for A-E")

# %% [markdown]
# **Explanation.**
#
# - **A:** 6 mice, one value each: $n = 6$.
# - **B:** 120 cells, but cells share a mouse; average them to 6 mouse values:
#   $n = 6$. This is the SuperPlot of Section 8.
# - **C:** the wells are technical replicates of their flask: $n = 3$.
# - **D:** the 20,000 genes are *variables*, not units: $n = 200$. There are
#   also 20,000 tests, which is the
#   [multiple testing](../../../glossary.md#multiple-testing) problem (Topic 8).
# - **E:** 20,000 cells from 4 people: $n = 4$. This is the single-cell
#   version of pseudoreplication (Topic 21).
#
# In D and E the big number is not $n$, and the two lead to different
# problems with opposite fixes.

# %% [markdown]
# ## What to take away
#
# 1. A **unit** is the thing that varies independently. Counting sub-samples
#    as units (pseudoreplication) is one of the most common errors in biology;
#    a SuperPlot shows it at a glance.
# 2. **Greek letters are the truth** ($\mu$, $\sigma$); Latin letters are your
#    estimates ($\bar y$, $s$).
# 3. A sample mean is **unbiased but noisy**: every experiment gives a
#    different answer, and the spread of those answers is the **standard
#    error**, $\sigma/\sqrt{n}$.
# 4. A larger $n$ reduces **noise**. It does nothing about **bias**.
# 5. What matters is the **size** of the sample, not the fraction of the
#    population it covers.
# 6. In Python: a value has a name and a type; arrays hold many numbers;
#    tables hold one row per unit; a loop repeats steps. And when you repeat
#    the same steps, it is time for a function.
#
# **Next:** [F2 Probability basics](F2_probability_basics.ipynb) writes our
# first functions and uses them to turn "how often" into numbers you can
# calculate with.
