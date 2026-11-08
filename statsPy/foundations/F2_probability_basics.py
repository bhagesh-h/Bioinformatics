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
# # Foundations 2: Probability, independence, and conditional probability
#
# **Curriculum link:** `stats.md` -> Part 0, §0.4, equations (0.5)-(0.16)
# ([0.4 Probability from scratch](../../../stats.md#04-probability-from-scratch))
# **Assumes:** `F1`.
#
# **Next:** [F3 Distributions](F3_distributions.ipynb).

# %% [markdown]
# ## Where we are
#
# F1 ended with two loose ends. The first was about the data: every [sample](../../../glossary.md#sample)
# gave a different [mean](../../../glossary.md#mean), so any answer we compute "could have come out
# otherwise". The mathematics of "could have come out otherwise" is
# **[probability](../../../glossary.md#probability)**, and it sits underneath
# every [p-value](../../../glossary.md#p-value),
# [confidence interval](../../../glossary.md#confidence-interval) and error
# rate in this course.
#
# The second loose end was about code: we typed the same few lines again and
# again. This notebook fixes that first, by writing **functions**, and then
# uses those functions to learn the rules of probability.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | probability as a long-run frequency | writing a function: `def`, arguments, `return` |
# | the "or" and "and" rules, and the assumption the "and" rule needs | comparisons that give True/False; `&` and `\|` |
# | [independence](../../../glossary.md#independent-events), the assumption biology breaks most often | a function that calls another function |
# | [conditional probability](../../../glossary.md#conditional-probability) and [Bayes' theorem](../../../glossary.md#bayes-theorem) | default values, and returning a table |
# | [expected value](../../../glossary.md#expected-value), [variance](../../../glossary.md#variance), and why averaging works | a function that draws a figure; the course library |

# %% [markdown]
# ## 0. Setup
#
# The same lines as in F1: find the course folder, load numpy, pandas,
# matplotlib and the course helpers, and fix the seed.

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

course.setup("F2_probability_basics")
rng = np.random.default_rng(1)

# %% [markdown]
# ## 1. Your first function
#
# In F1 we drew a sample and took its mean in three different places. Each
# time the lines were nearly the same. A **function** packs those lines up
# under one name. You write it once; after that, one short line runs it.
#
# A function in Python looks like this:
#
# ```python
# def name_of_function(first_input, second_input):
#     """What the function does (the docstring)."""
#     ...lines that do the work...
#     return the_answer
# ```
#
# - `def` starts the definition; the name follows.
# - The names in brackets are the **arguments**: the inputs. Inside the
#   function they act like ordinary [variables](../../../glossary.md#variable).
# - The text in triple quotes is the **docstring**. It says what the function
#   does, what goes in and what comes out. `help(name_of_function)` prints it.
# - `return` hands the answer back to whoever called the function.
# - Everything that belongs to the function is indented by four spaces.
#
# Our first function draws one random sample and returns its mean. The second
# one *calls the first* many times, which is the experiment-repeating loop of
# F1 Section 7 written once and for all. Its last argument, `n_repeats=1000`,
# has a **default value**: if you do not give it, it is 1000.
#
# The first line of the cell is a comment that says these two functions are
# also saved in the **course library**, in the file `statsPy/biostat/sampling.py`.
# Later notebooks load them from there instead of writing them again. F4 shows
# how that works; for now, notice the comment whenever you see it.

# %%
# Saved in the course library as biostat/sampling.py
def mean_of_random_sample(values, n, rng):
    """Draw n different values at random from `values` and return their mean.

    values  the population to sample from (a numpy array)
    n       the sample size
    rng     the random number generator, np.random.default_rng(seed)
    """
    sample = rng.choice(values, n, replace=False)
    return np.mean(sample)


def sampling_distribution(values, n, rng, n_repeats=1000):
    """Repeat the experiment "sample n values and take the mean" many times.

    Returns a numpy array with one sample mean per repeat. Its spread is the
    standard error of the mean for samples of size n.
    """
    means = np.zeros(n_repeats)               # n_repeats zeros, filled in below
    for i in range(n_repeats):
        means[i] = mean_of_random_sample(values, n, rng)
    return means

# %% [markdown]
# Defining a function prints nothing; it only stores the recipe. Now we
# **call** it. We remake F1's [population](../../../glossary.md#population) of 100,000 mouse weights and rebuild
# F1's sampling-distribution table. In F1 that took a loop inside a loop; now
# each row is one function call.
#
# The arguments can be given by position (`sampling_distribution(population,
# 10, rng)`) or by name (`n_repeats=2000`). Naming them makes a call easier to
# read.

# %%
population = rng.normal(24, 2, 100_000)
sigma = np.std(population)

print("one sample of 10, its mean:", round(mean_of_random_sample(population, 10, rng), 3))

rows = []
for n in [3, 10, 30, 100]:
    means = sampling_distribution(population, n, rng)
    rows.append({"n": n, "SD of the means": np.std(means, ddof=1),
                 "sigma / sqrt(n)": sigma / np.sqrt(n)})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** The same pattern as in F1: the spread of the sample means
# follows $\sigma/\sqrt{n}$. The difference is in the code. The loop over
# repeats now lives inside `sampling_distribution`, written once, and every
# later notebook can use it.

# %% [markdown]
# ## 2. A function that draws a figure
#
# F1 also drew many [histograms](../../../glossary.md#histogram), each followed by a vertical line for the true
# mean and a legend. That is another repeated block, so it becomes another
# function.
#
# A matplotlib figure has two layers: the **figure** (`fig`, the whole page)
# and one or more **axes** (`ax`, a single panel with its own x and y axis).
# Plot functions in this course take an `ax` as their first argument and draw
# on it. That way the same function can fill one panel of a bigger figure.
#
# The function takes a **dictionary** of vertical lines, label to position,
# for example `{"true mean": 24.0}`. Each line gets the next colour from the
# course palette, `PALETTE`, a dictionary of named colours used in every
# figure of the course: blue for data, red for the truth, grey for background.

# %%
# Saved in the course library as biostat/plots.py
PALETTE = {"blue": "#2166ac", "red": "#b2182b", "orange": "#e08214",
           "green": "#1b7837", "purple": "#762a83", "grey": "#636363",
           "light": "#bdbdbd"}
LINE_COLOURS = ["#b2182b", "#2166ac", "#e08214", "#1b7837", "#762a83"]


def hist_with_lines(ax, values, lines=None, bins=40, color="#2166ac",
                    title="", xlabel="", ylabel="count", density=False):
    """Draw a histogram of `values` on `ax`, with labelled vertical lines.

    ax       the panel to draw on (from plt.subplots)
    values   the numbers to show
    lines    a dictionary {label: x position}; each gets a vertical line
    bins     the number of bins, or the bin edges
    density  True rescales the bars so their total area is 1
    Returns the panel, so more can be drawn on it.
    """
    ax.hist(values, bins=bins, color=color, alpha=0.75, density=density)
    if lines:
        for i, (label, x) in enumerate(lines.items()):
            ax.axvline(x, color=LINE_COLOURS[i % len(LINE_COLOURS)],
                       linewidth=2, linestyle="-" if i == 0 else "--", label=label)
        ax.legend(fontsize=8)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    return ax

# %% [markdown]
# Two new pieces of Python appear inside it. `enumerate(...)` counts as it
# loops, giving `i = 0, 1, 2, ...` together with each item, and
# `lines.items()` gives the label and the position of each line as a pair.
# `i % len(LINE_COLOURS)` is the remainder after division, so the colours
# start again from the first if there are more lines than colours.
#
# Here it is in use: the [sampling distribution](../../../glossary.md#sampling-distribution) for $n = 10$, now in four lines.

# %%
means_10 = sampling_distribution(population, 10, rng)

fig, ax = plt.subplots(figsize=(6.5, 3.4))
hist_with_lines(ax, means_10, lines={"true mean": np.mean(population)},
                title="1,000 experiments with n = 10", xlabel="sample mean (g)",
                ylabel="experiments")
course.show(fig, "sampling_distribution_n10")

# %% [markdown]
# **What you see.** The familiar bell of sample means, centred on the truth.
# With the two functions written, we can turn to probability itself.

# %% [markdown]
# ## 3. A probability is a long-run frequency
#
# Why does the histogram above have that shape, and how often does an
# experiment miss by more than 1 g? Questions like these need probability.
#
# "The probability of heads is 0.5" is a claim about what happens if you keep
# flipping, not about the next flip. If you repeat a process $n$ times and the
# [outcome](../../../glossary.md#outcome) $A$ happens $n_A$ times, then
#
# $$P(A) \approx \frac{n_A}{n} \quad\text{for large } n, \qquad \sum_{\text{all outcomes } o} P(o) = 1$$
#
# where $P(A)$ is the probability of $A$, $n_A$ the number of times it
# happened in $n$ tries, and the second formula (eq. (0.5)) says the
# probabilities of all possible outcomes add up to 1.
#
# To watch this happen we need two small functions. `simulate_events` makes
# $n$ yes/no outcomes, each "yes" with a given probability. It works by
# drawing [uniform](../../../glossary.md#uniform-distribution) random numbers between 0 and 1 (`rng.random(n)`): a number
# is below 0.3 with probability 0.3, so `rng.random(n) < 0.3` is True about
# 30% of the time. `running_proportion` gives the proportion of "yes" after
# each try: `np.cumsum` is the running total (1st, 1st + 2nd, ...), and
# `np.arange(1, n + 1)` is the count of tries so far (1, 2, ..., n).
#
# Arithmetic on True/False treats True as 1 and False as 0, so the mean of a
# True/False array is the proportion of True, exactly like the 0/1 column in
# F1.

# %%
# Saved in the course library as biostat/probability.py
def simulate_events(probability, n, rng):
    """Return n True/False outcomes, each True with the given probability."""
    return rng.random(n) < probability


def running_proportion(events):
    """The proportion of True after 1, 2, ..., n tries (one value per try)."""
    tries_so_far = np.arange(1, len(events) + 1)
    return np.cumsum(events) / tries_so_far

# %% [markdown]
# Now four people each flip a fair coin 20,000 times and we follow their
# running proportion of heads.

# %%
fig, ax = plt.subplots()
for colour in ["blue", "orange", "green", "purple"]:
    flips = simulate_events(0.5, 20_000, rng)          # True = heads
    ax.plot(np.arange(1, 20_001), running_proportion(flips),
            color=PALETTE[colour], linewidth=1)
ax.axhline(0.5, color=PALETTE["red"], linestyle="--", linewidth=1.5)
ax.set_xscale("log")
ax.set_ylim(0, 1)
ax.set_xlabel("number of flips (log scale)")
ax.set_ylabel("proportion of heads so far")
ax.set_title("Four sequences of coin flips settle on P(heads) = 0.5")
course.show(fig, "long_run_frequency")

# %% [markdown]
# **What you see.** All four lines wander over the first 100 flips and then
# pinch together around 0.5. That value is the probability. It says nothing
# about the *next* flip. A probability describes a repeated process, never a
# single outcome, which is exactly what makes confidence intervals and
# p-values easy to misread (F5).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.5")

# %% [markdown]
# ## 4. "Or" adds
#
# Once probabilities are long-run frequencies, the rules for combining them
# follow from counting. The first rule: if two outcomes cannot happen together
# (a die cannot show 1 and 2 at once), the chance of one *or* the other is the
# sum (eq. (0.6)):
#
# $$P(A \text{ or } B) = P(A) + P(B) \qquad \text{(if } A, B \text{ cannot both happen)}$$
#
# where $A$ = "the die shows 1" and $B$ = "the die shows 2", each with
# probability $1/6 \approx 0.167$.
#
# | Python | Meaning |
# |---|---|
# | `rng.integers(1, 7, n)` | n whole numbers from 1 to 6 (the 7 is excluded) |
# | `die == 1` | True where the roll is 1, False elsewhere (note the double `==`) |
# | `(die == 1) \| (die == 2)` | True if either is True ("or") |

# %%
die = rng.integers(1, 7, 200_000)
p_one = np.mean(die == 1)
p_two = np.mean(die == 2)
p_one_or_two = np.mean((die == 1) | (die == 2))

print(f"P(1) = {p_one:.4f}   P(2) = {p_two:.4f}")
print(f"P(1) + P(2)        = {p_one + p_two:.4f}   <- the rule")
print(f"P(1 or 2) observed = {p_one_or_two:.4f}")

# %%
face_proportions = [np.mean(die == face) for face in range(1, 7)]
bar_colours = [PALETTE["red"]] * 2 + [PALETTE["light"]] * 4

fig, ax = plt.subplots(figsize=(6, 3.2))
ax.bar(range(1, 7), face_proportions, color=bar_colours)
ax.axhline(1 / 6, color="black", linestyle=":", linewidth=1)
ax.set_xlabel("die shows")
ax.set_ylabel("proportion of rolls")
ax.set_title("P(1 or 2) = red + red = 1/6 + 1/6")
course.show(fig, "die")

# %% [markdown]
# **What you see.** Both numbers are about $2/6 = 0.333$; in the picture
# "1 or 2" is the two red bars together. The line
# `[np.mean(die == face) for face in range(1, 7)]` is a **list
# comprehension**: a one-line loop that builds a list, one element per face.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.6")

# %% [markdown]
# ## 5. "And" multiplies, but only for independent events
#
# The second rule is the one that matters most in biology, because it comes
# with a condition. Two [events](../../../glossary.md#event) are
# **independent** when knowing one happened tells you nothing about the other.
# Then the chance of both is the product (eq. (0.7)):
#
# $$P(A \text{ and } B) = P(A) \times P(B) \qquad \text{(if } A, B \text{ are independent)}$$
#
# where $A$ = "coin 1 lands heads" and $B$ = "coin 2 lands heads".
#
# To see the condition fail, we compare two separate coins with two coins
# *welded together*, so they always land the same way. Each coin on its own
# is fair in both cases. `&` means "and": True only where both are True.
#
# Writing the comparison as a function means we can check any pair of coins
# with one call.

# %%
def and_rule_check(name, first, second):
    """Compare the product rule with the observed chance of both being True."""
    return {"pair": name,
            "P(first)": np.mean(first),
            "P(second)": np.mean(second),
            "product rule": np.mean(first) * np.mean(second),
            "P(both) observed": np.mean(first & second)}


coin_1 = simulate_events(0.5, 200_000, rng)
coin_2 = simulate_events(0.5, 200_000, rng)     # flipped separately
coin_3 = coin_1.copy()                           # welded to coin 1: always the same

coins = pd.DataFrame([and_rule_check("two separate coins", coin_1, coin_2),
                      and_rule_check("two welded coins", coin_1, coin_3)])
course.show_table(coins)

# %%
fig, axes = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True)
for ax, (row_number, row) in zip(axes, coins.iterrows()):
    observed_colour = PALETTE["blue"] if row_number == 0 else PALETTE["red"]
    ax.bar(["product rule", "observed"], [row["product rule"], row["P(both) observed"]],
           color=[PALETTE["light"], observed_colour])
    ax.set_title(row["pair"])
    ax.set_ylim(0, 0.6)
axes[0].set_ylabel("P(both heads)")
course.show(fig, "independence")

# %% [markdown]
# **What you see.** For separate coins the product (0.25) matches what
# happened. For welded coins each coin is still fair, yet two heads happen half
# the time, not a quarter: the rule is wrong by a factor of 2. The rule was
# never about the single coins; it was about their **[independence](../../../glossary.md#independence-of-observations)**.
#
# `coins.iterrows()` loops over the rows of a table, giving each row's number
# and its values.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.7", "0.25")

# %% [markdown]
# ## 6. Independence at the scale of an experiment
#
# Welded coins look silly, but they are the F1 SuperPlot in disguise. Cells
# from one mouse are partly "welded" to each other through the mouse they share.
# What does that do to the mean of an experiment?
#
# Compare two designs that each produce 120 numbers: **(a)** 120 independent
# measurements; **(b)** 6 mice x 20 cells, where the cells of one mouse share
# that mouse's level. For (b), `stats.md` eq. (0.33) gives the variance of the
# mean:
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n m}\big[1 + (m - 1)\rho\big]$$
#
# where $n = 6$ mice, $m = 20$ cells per mouse, $\sigma^2$ the total variance
# of one measurement, and $\rho$ the
# [intraclass correlation](../../../glossary.md#intraclass-correlation): the
# share of the variance that lies between mice. The naive formula
# $s/\sqrt{nm}$ leaves out the bracket. That is the product rule used where
# independence fails.
#
# The function below makes one clustered dataset. It will come back in F4,
# in Topic 1 and in Topic 14, so it goes into the library, in a file for
# functions that make up data: `biostat/simulate.py`.

# %%
# Saved in the course library as biostat/simulate.py
def clustered_sample(n_units, per_unit, sd_between, sd_within, rng, mean=0.0):
    """Simulate `per_unit` measurements on each of `n_units` units (e.g. cells in mice).

    Each unit gets its own level, mean + Normal(0, sd_between); each
    measurement adds its own noise, Normal(0, sd_within). Returns two arrays
    of length n_units * per_unit: the values and the unit each belongs to.
    """
    unit_level = rng.normal(mean, sd_between, n_units)
    unit = np.repeat(np.arange(n_units), per_unit)
    values = unit_level[unit] + rng.normal(0, sd_within, n_units * per_unit)
    return values, unit

# %% [markdown]
# A function can return two things at once, separated by a comma.
# `values, unit = clustered_sample(...)` unpacks them into two names. Here we
# only need the values, so the second name is `_`.
#
# Now we run each design 4,000 times. In each run we keep the mean, and for
# design (b) also the naive SE, $s/\sqrt{120}$. The total variance of one
# measurement is 2 in both designs: for (b) it is 1 between mice plus 1
# within, so $\rho = 0.5$.

# %%
N_MICE = 6
CELLS = 20
REPEATS = 4000

means_independent = np.zeros(REPEATS)
means_clustered = np.zeros(REPEATS)
naive_se_clustered = np.zeros(REPEATS)
for r in range(REPEATS):
    independent = rng.normal(0, np.sqrt(2), N_MICE * CELLS)
    clustered, _ = clustered_sample(N_MICE, CELLS, sd_between=1, sd_within=1, rng=rng)
    means_independent[r] = np.mean(independent)
    means_clustered[r] = np.mean(clustered)
    naive_se_clustered[r] = np.std(clustered, ddof=1) / np.sqrt(N_MICE * CELLS)

rho = 1 / (1 + 1)
formula = np.sqrt(2 / (N_MICE * CELLS) * (1 + (CELLS - 1) * rho))
course.show_table(pd.DataFrame({
    "quantity": ["(a) 120 independent: true SD of the mean",
                 "(b) 6 mice x 20 cells: true SD of the mean",
                 "(b) what s / sqrt(120) claims",
                 "(b) eq. (0.33)"],
    "value": [np.std(means_independent), np.std(means_clustered),
              np.mean(naive_se_clustered), formula]}), digits=4)

# %% [markdown]
# **What you see.** Both designs have 120 rows, but the mean of (b) varies
# about 3 times as much, exactly as eq. (0.33) predicts. The naive formula
# reports the precision of (a) for data from (b). Our histogram function shows
# the two sampling [distributions](../../../glossary.md#distribution); the arrow is the 95% range the naive formula
# claims for (b).

# %%
fig, ax = plt.subplots()
bins = np.linspace(-1.6, 1.6, 60)
hist_with_lines(ax, means_independent, bins=bins, color=PALETTE["blue"])
hist_with_lines(ax, means_clustered, bins=bins, color=PALETTE["red"],
                title="Same number of rows, very different uncertainty",
                xlabel="mean of one experiment", ylabel="experiments (of 4000)")
naive = np.mean(naive_se_clustered)
ax.annotate("", xy=(1.96 * naive, 740), xytext=(-1.96 * naive, 740),
            arrowprops={"arrowstyle": "<->", "color": "black"})
ax.text(0, 765, "what the naive 95% range claims for (b)", ha="center", fontsize=9)
ax.text(-1.55, 500, "blue: (a) 120 independent\nred: (b) 6 mice x 20 cells", fontsize=9)
ax.set_ylim(0, 820)
course.show(fig, "pseudoreplication")

# %% [markdown]
# **What you see.** The blue histogram (independent data) is narrow; the red
# one (clustered data) is about three times wider. The arrow fits blue, not
# red. This is [pseudoreplication](../../../glossary.md#pseudoreplication) in
# numbers. In exercise E1 it turns $p = 0.06$ into $p = 2 \times 10^{-12}$.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.33")

# %% [markdown]
# ## 7. Conditional probability: $P(A \mid B)$ is not $P(B \mid A)$
#
# So far every probability was about the whole population of outcomes. Often
# we know something already and want the probability *given* that. A patient
# has tested positive: how likely is it that they have the disease?
#
# $P(A \mid B)$, "the probability of $A$ given $B$", is the probability of $A$
# among only the cases where $B$ happened (eq. (0.8)). Turning it around needs
# **Bayes' theorem** (eq. (0.9)):
#
# $$P(A \mid B) = \frac{P(A \text{ and } B)}{P(B)}, \qquad
# P(A \mid B) = \frac{P(B \mid A)\,P(A)}{P(B)}$$
#
# where $P(A \text{ and } B)$ is the chance both happen and $P(B)$ the overall
# chance of $B$. In a screening test, $A$ = "has the disease" and $B$ = "tests
# positive". Then $P(B \mid A)$ is the **sensitivity**, $P(A)$ the
# **prevalence**, and $P(A \mid B)$, the positive predictive value, is what
# the patient wants to know.
#
# We write two functions. `screening_test` simulates people and test results
# and returns them as a table. `positive_predictive_value` computes
# $P(A \mid B)$ straight from Bayes' theorem, with
# $P(B) = \text{sens} \times \text{prev} + (1 - \text{spec}) \times (1 - \text{prev})$:
# the positives come from the ill who are caught plus the healthy who are
# wrongly flagged. Having both lets us check the formula against the
# simulation.
#
# `np.where(condition, x, y)` takes `x` where the condition is True and `y`
# where it is False: the ill test positive with probability `sensitivity`, the
# healthy with probability `1 - specificity`.

# %%
# Saved in the course library as biostat/probability.py
def screening_test(n_people, prevalence, sensitivity, specificity, rng):
    """Simulate a disease screen. Returns a table with one row per person and
    two True/False columns: `diseased` and `positive`."""
    diseased = simulate_events(prevalence, n_people, rng)
    positive_if_ill = simulate_events(sensitivity, n_people, rng)
    positive_if_healthy = simulate_events(1 - specificity, n_people, rng)
    positive = np.where(diseased, positive_if_ill, positive_if_healthy)
    return pd.DataFrame({"diseased": diseased, "positive": positive})


def positive_predictive_value(prevalence, sensitivity, specificity):
    """P(diseased | positive) from Bayes' theorem (stats.md eq. (0.9))."""
    p_positive = sensitivity * prevalence + (1 - specificity) * (1 - prevalence)
    return sensitivity * prevalence / p_positive

# %% [markdown]
# Now one million people, 1% of them ill, and a test that is 99% sensitive
# and 95% specific (5% of healthy people test positive).
#
# | Python | Meaning |
# |---|---|
# | `people[people["diseased"]]` | only the rows where `diseased` is True |
# | `pd.crosstab(a, b)` | count every combination of two columns |

# %%
people = screening_test(1_000_000, prevalence=0.01, sensitivity=0.99,
                        specificity=0.95, rng=rng)
print(pd.crosstab(people["diseased"], people["positive"]))

ill = people[people["diseased"]]
tested_positive = people[people["positive"]]
print(f"\nP(positive | diseased) = {np.mean(ill['positive']):.3f}   (the sensitivity)")
print(f"P(diseased | positive) = {np.mean(tested_positive['diseased']):.3f}   (simulated)")
print(f"P(diseased | positive) = {positive_predictive_value(0.01, 0.99, 0.95):.3f}   (Bayes' theorem)")

# %% [markdown]
# **What you see.** The test catches 99% of ill people, yet only about 17% of
# positives are ill, and Bayes' theorem gives the same 0.167 as the
# simulation. Healthy people outnumber ill ones 99 to 1, so a 5% false-positive
# *rate* produces far more false positives than true ones. Counting them makes
# it plain.

# %%
true_positives = int(np.sum(people["positive"] & people["diseased"]))
false_positives = int(np.sum(people["positive"] & ~people["diseased"]))

fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.bar(["true positives\n(ill)", "false positives\n(healthy)"],
       [true_positives, false_positives], color=[PALETTE["green"], PALETTE["red"]])
for position, count in enumerate([true_positives, false_positives]):
    ax.text(position, count + 800, f"{count:,}", ha="center")
ax.set_ylim(0, false_positives * 1.2)
ax.set_ylabel("people with a positive test")
share = true_positives / (true_positives + false_positives)
ax.set_title(f"P(diseased | positive) = {true_positives:,} / "
             f"{true_positives + false_positives:,} = {share:.2f}")
course.show(fig, "screening")

# %% [markdown]
# `~` means "not": `~people["diseased"]` is True for the healthy.
#
# This asymmetry is also the classic p-value mistake (F5). A p-value is
# $P(\text{data this extreme} \mid \text{no effect})$, but people read it as
# $P(\text{no effect} \mid \text{data this extreme})$. Those two can be as
# different as 0.99 and 0.17.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.8", "0.9")

# %% [markdown]
# ## 8. Expected value and variance
#
# The rules so far were about single events. A measurement like a weight is a
# number that varies, and for those we need two summaries: where it is centred
# and how far it spreads. Formally, for a random quantity $X$ (eqs.
# (0.10)-(0.13)):
#
# $$E[X] = \mu, \qquad \operatorname{Var}(X) = E\big[(X - \mu)^2\big] = \sigma^2, \qquad \sigma = \sqrt{\operatorname{Var}(X)}$$
#
# where $E[\cdot]$ is the expected value (the long-run average), $\mu$ the
# mean, $\operatorname{Var}(X)$ the variance (the long-run average *squared*
# distance from $\mu$) and $\sigma$ the
# [standard deviation](../../../glossary.md#standard-deviation), in the
# original units.
#
# Why square the distances? Try the alternatives on 500,000 values with
# $\mu = 10$ and $\sigma = 3$.

# %%
MU = 10.0
SIGMA = 3.0
x = rng.normal(MU, SIGMA, 500_000)

course.show_table(pd.DataFrame({
    "average of": ["(X - mu)", "|X - mu|", "(X - mu)^2  = variance", "sqrt of the variance = SD"],
    "value": [np.mean(x - MU), np.mean(np.abs(x - MU)), np.mean((x - MU) ** 2),
              np.sqrt(np.mean((x - MU) ** 2))]}), digits=4)

# %% [markdown]
# **What you see.** The plain average distance is 0, because positive and
# negative distances cancel. The average absolute distance works but is hard to
# do algebra with. The average squared distance is the variance, 9, and its
# square root, 3, is the SD.
#
# A rule of thumb follows for bell-shaped data: about 68% of values lie within
# 1 SD of the mean and about 95% within 2 SD. The function below measures that
# fraction for any data, so Problem 3 can test whether the rule survives
# skewed data.

# %%
def fraction_within(values, k):
    """The fraction of values within k standard deviations of their mean."""
    distance = np.abs(values - np.mean(values))
    return np.mean(distance < k * np.std(values))


within_1 = fraction_within(x, 1)
within_2 = fraction_within(x, 2)

fig, ax = plt.subplots()
bins = np.linspace(-2, 22, 80)
ax.hist(x, bins=bins, color=PALETTE["light"])
ax.hist(x[np.abs(x - MU) < 2 * SIGMA], bins=bins, color=PALETTE["orange"], alpha=0.6,
        label=f"within 2 SD: {within_2:.1%}")
ax.hist(x[np.abs(x - MU) < SIGMA], bins=bins, color=PALETTE["red"], alpha=0.6,
        label=f"within 1 SD: {within_1:.1%}")
ax.set_xlabel("x")
ax.set_ylabel("count")
ax.set_title("mu = 10, sigma = 3")
ax.legend()
course.show(fig, "sd_bands")

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.10", "0.13")

# %% [markdown]
# ## 9. Variances add for independent things, so averaging works
#
# We can now explain the $\sigma/\sqrt{n}$ that keeps appearing. It comes from
# one more rule. The variance of a sum has a
# [covariance](../../../glossary.md#covariance) term (eq. (0.15)):
#
# $$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y) + 2\operatorname{Cov}(X, Y)$$
#
# where $\operatorname{Cov}(X, Y)$ (eq. (0.16)) is 0 when $X$ and $Y$ are
# independent. Averaging $n$ independent values then divides the variance by
# $n$ (eqs. (0.27)-(0.28)):
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar Y) = \frac{\sigma}{\sqrt n}$$
#
# where $\bar Y$ is the average of $n$ values each with SD $\sigma$, and SE the
# [standard error](../../../glossary.md#standard-error).
#
# First the sum rule, for an independent pair and for a pair where the second
# is a copy of the first.

# %%
X = rng.normal(0, 1, 200_000)
Y = rng.normal(0, 1, 200_000)
Z = X.copy()

course.show_table(pd.DataFrame({
    "pair": ["X, Y independent", "X, Z identical"],
    "Var(X) + Var(second)": [np.var(X) + np.var(Y), np.var(X) + np.var(Z)],
    "Var(X + second) observed": [np.var(X + Y), np.var(X + Z)]}))

# %% [markdown]
# **What you see.** Independent: the variances add, 1 + 1 = 2. Identical: the
# sum has variance 4. The extra 2 is the covariance term.
#
# Now the averaging rule. `sd_of_average` repeats "average k independent
# values" many times and returns the SD of those averages. `rng.normal(0, 1,
# (n_repeats, k))` makes a **matrix** with `n_repeats` rows and `k` columns,
# and `np.mean(..., axis=1)` averages along each row, giving one average per
# repeat.

# %%
def sd_of_average(k, rng, n_repeats=20_000):
    """SD of the average of k independent Normal(0, 1) values, by simulation."""
    draws = rng.normal(0, 1, (n_repeats, k))
    averages = np.mean(draws, axis=1)
    return np.std(averages)


ks = [1, 4, 16, 64, 256]
simulated = [sd_of_average(k, rng) for k in ks]

fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(ks, simulated, "o", color=PALETTE["red"], markersize=8, label="simulated SD of the average")
k_grid = np.logspace(0, np.log10(256), 50)
ax.plot(k_grid, 1 / np.sqrt(k_grid), color=PALETTE["blue"], label="sigma / sqrt(k)")
ax.set_xscale("log", base=2)
ax.set_yscale("log", base=2)
ax.set_xlabel("k values averaged")
ax.set_ylabel("SD of the average")
ax.set_title("Quadruple the sample, halve the standard error")
ax.legend()
course.show(fig, "se_vs_n")

# %% [markdown]
# **What you see.** The red points sit on the blue curve $1/\sqrt{k}$; on
# log-log axes it is a straight line. To halve your uncertainty you must
# **quadruple** your sample, and the rule needs **independence**: 20 cells
# from each of 6 mice do not divide the variance by 120 (Section 6).
#
# F3 takes the next step: instead of simulating a quantity and looking at its
# histogram, it writes the whole shape down as a formula, a distribution.
#
# # Problems
#
# Replace every `___` and run the cell; the solution is commented out below
# each problem. Each problem reuses a function from above, so most of the work
# is one well-chosen call.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.15", "0.16", "0.27", "0.28")

# %% [markdown]
# ## Problem 1: The same test in a different population
#
# The screening figure showed that most positives are false at 1% prevalence.
# Tests are often moved from the general population to a high-risk clinic.
#
# **Your task.** For each prevalence, simulate 400,000 people with the same
# test (99% sensitive, 95% specific) using `screening_test`, and compute
# $P(\text{diseased} \mid \text{positive})$ from the simulation and from
# `positive_predictive_value`.
#
# **Hint.** $P(\text{diseased} \mid \text{positive})$ is the mean of the
# `diseased` column among the rows where `positive` is True.
#
# **What you should see.** The two right-hand columns agree, and they climb
# from near 0 to near 1 as the prevalence grows.

# %%
with exercise():
    rows = []
    for prevalence in [0.001, 0.01, 0.1, 0.3, 0.6]:
        people = screening_test(400_000, ___, 0.99, 0.95, rng)
        positives = people[people["positive"]]
        rows.append({"prevalence": prevalence,
                     "P(diseased | pos), simulated": np.mean(positives["diseased"]),
                     "P(diseased | pos), Bayes": ___})
    ppv = pd.DataFrame(rows)
    course.show_table(ppv)
    fig, ax = plt.subplots(figsize=(6, 3.4))
    ax.plot(ppv["prevalence"], ppv["P(diseased | pos), Bayes"], "o-", color=PALETTE["red"])
    ax.set_xscale("log")
    ax.set_xlabel("prevalence")
    ax.set_ylabel("P(diseased | positive)")
    ax.set_title("Same test, different populations")
    course.show(fig, "problem1_prevalence")
## SOLUTION (uncomment to check)
# rows = []
# for prevalence in [0.001, 0.01, 0.1, 0.3, 0.6]:
#     people = screening_test(400_000, prevalence, 0.99, 0.95, rng)
#     positives = people[people["positive"]]
#     rows.append({"prevalence": prevalence,
#                  "P(diseased | pos), simulated": np.mean(positives["diseased"]),
#                  "P(diseased | pos), Bayes": positive_predictive_value(prevalence, 0.99, 0.95)})
# ppv = pd.DataFrame(rows)
# course.show_table(ppv)
# fig, ax = plt.subplots(figsize=(6, 3.4))
# ax.plot(ppv["prevalence"], ppv["P(diseased | pos), Bayes"], "o-", color=PALETTE["red"])
# ax.set_xscale("log")
# ax.set_xlabel("prevalence")
# ax.set_ylabel("P(diseased | positive)")
# ax.set_title("Same test, different populations")
# course.show(fig, "problem1_prevalence")

# %% [markdown]
# **Explanation.** The test has not changed. What changes is how likely the
# disease was *before* testing: at 0.1% prevalence a positive is almost always
# false, at 60% almost always real. That is Bayes' theorem, and it is why
# $p = 0.04$ means something different for one planned hypothesis than for the
# 500th gene you looked at (Topic 8).

# %% [markdown]
# ## Problem 2: How much does dependence cost?
#
# Section 6 used one strength of mouse effect. Now vary it.
#
# **Your task.** For each mouse SD, simulate 2,000 experiments of 6 mice x 20
# cells with `clustered_sample`, and compare the true SD of the mean with the
# naive $s/\sqrt{120}$.
#
# **Hints.** The between-mouse SD is the third argument of `clustered_sample`.
# The naive SE of one experiment is `np.std(values, ddof=1) / np.sqrt(120)`.
#
# **What you should see.** A ratio of 1 with no mouse effect; about 4 with
# mouse SD 1.5, matching $\sqrt{1 + (m - 1)\rho}$ with $m = 20$.

# %%
with exercise():
    rows = []
    for sd_mouse in [0.0, 0.3, 0.7, 1.5]:
        means = np.zeros(2000)
        naive = np.zeros(2000)
        for r in range(2000):
            values, _ = clustered_sample(6, 20, ___, 1.0, rng)
            means[r] = np.mean(values)
            naive[r] = ___
        rho = sd_mouse ** 2 / (sd_mouse ** 2 + 1)
        rows.append({"mouse SD": sd_mouse, "ICC rho": rho,
                     "true SD of mean": np.std(means),
                     "naive s/sqrt(120)": np.mean(naive),
                     "too small by": np.std(means) / np.mean(naive),
                     "sqrt(1 + 19 rho)": np.sqrt(1 + 19 * rho)})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for sd_mouse in [0.0, 0.3, 0.7, 1.5]:
#     means = np.zeros(2000)
#     naive = np.zeros(2000)
#     for r in range(2000):
#         values, _ = clustered_sample(6, 20, sd_mouse, 1.0, rng)
#         means[r] = np.mean(values)
#         naive[r] = np.std(values, ddof=1) / np.sqrt(120)
#     rho = sd_mouse ** 2 / (sd_mouse ** 2 + 1)
#     rows.append({"mouse SD": sd_mouse, "ICC rho": rho,
#                  "true SD of mean": np.std(means),
#                  "naive s/sqrt(120)": np.mean(naive),
#                  "too small by": np.std(means) / np.mean(naive),
#                  "sqrt(1 + 19 rho)": np.sqrt(1 + 19 * rho)})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** With $\rho = 0$ the cells really are independent and the
# naive formula is right. As $\rho$ grows, the "too small by" column follows
# $\sqrt{1 + (m - 1)\rho}$, the square root of the
# [design effect](../../../glossary.md#design-effect) (Topic 1, eq. (1.8)).
# Even $\rho = 0.08$ costs a factor of 1.5. The fix is to analyse at the level
# of the [unit](../../../glossary.md#unit) (F1, Problem 3) or to [model](../../../glossary.md#model) the
# grouping with a [mixed model](../../../glossary.md#mixed-model) (Topic 14).

# %% [markdown]
# ## Problem 3: Does the 68-95 rule survive skew?
#
# Gene expression and concentrations are usually right-skewed: most values are
# modest and a few are huge. Here is such a variable, drawn with our histogram
# function.

# %%
skewed = rng.lognormal(np.log(100), 0.9, 200_000)

fig, ax = plt.subplots()
hist_with_lines(ax, skewed[skewed < 800], bins=80, color=PALETTE["purple"],
                lines={f"mean {np.mean(skewed):.0f}": np.mean(skewed),
                       f"median {np.median(skewed):.0f}": np.median(skewed)},
                title="A right-skewed variable (log-normal)", xlabel="expression")
course.show(fig, "skewed")

# %% [markdown]
# This is a [log-normal](../../../glossary.md#log-normal-distribution)
# variable, a shape typical of expression data; the mean sits well to the
# right of the [median](../../../glossary.md#median).
#
# **Your task.** For the [skewed](../../../glossary.md#skewness) variable and
# for its logarithm, use `fraction_within` to get the fraction within 1 SD and
# 2 SD of the mean, and compute the fraction below the mean.
#
# **Hint.** "Below the mean" is `values < np.mean(values)`; the mean of that
# is the fraction.
#
# **What you should see.** Raw: more than 68% within 1 SD and about two
# thirds below the mean. Logged: 68%, 95% and 50%.

# %%
with exercise():
    rows = []
    for name, values in [("skewed", skewed), ("log(skewed)", np.log(skewed))]:
        rows.append({"variable": name,
                     "within 1 SD": fraction_within(values, ___),
                     "within 2 SD": fraction_within(values, 2),
                     "below the mean": np.mean(___)})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for name, values in [("skewed", skewed), ("log(skewed)", np.log(skewed))]:
#     rows.append({"variable": name,
#                  "within 1 SD": fraction_within(values, 1),
#                  "within 2 SD": fraction_within(values, 2),
#                  "below the mean": np.mean(values < np.mean(values))})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** On the raw scale about two thirds of values sit *below*
# the mean: a few huge values drag the mean above the typical value. Taking
# logs turns multiplicative, skewed variation into additive, symmetric
# variation, and the rule works again. This is why expression and
# concentrations are analysed on a
# [log scale](../../../glossary.md#log-transform) (Topic 2).

# %% [markdown]
# ## What to take away
#
# 1. A probability is a **long-run frequency** of a repeated process.
# 2. "Or" adds; "and" multiplies **only under independence**.
# 3. **Independence is the assumption biology breaks**: clustered measurements
#    make the naive SE too small by $\sqrt{1 + (m - 1)\rho}$.
# 4. $P(A \mid B) \neq P(B \mid A)$: a 99%-sensitive test can give mostly
#    false positives, and a p-value is not the probability of no effect.
# 5. Variance is the average **squared** distance from the mean; SD is its
#    square root.
# 6. Variances **add for independent things**, so $\mathrm{SE} = \sigma/\sqrt n$.
# 7. In Python: a function has a name, arguments, a docstring and a `return`.
#    Write one whenever you are about to repeat yourself. The ones worth
#    keeping go into the course library.
#
# **Next:** [F3 Distributions](F3_distributions.ipynb) writes whole shapes of
# variation as formulas, and introduces **classes**: a way to keep a formula
# and the functions that use it together.
