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
#
# ## Why you need this
#
# Your [sample](../../../glossary.md#sample) could have come out otherwise: F1 showed a different sample [mean](../../../glossary.md#mean)
# every time. **[Probability](../../../glossary.md#probability)** is the
# mathematics of "could have come out otherwise", and it sits underneath every
# [p-value](../../../glossary.md#p-value), [confidence interval](../../../glossary.md#confidence-interval) and error rate in this course.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | probability as a long-run frequency | comparisons that give TRUE/FALSE (`x == 1`) |
# | the "or" and "and" rules, and the assumption the "and" rule needs | combining conditions (`&`, `\|`) |
# | [independence](../../../glossary.md#independent-events), the assumption biology breaks most often | the mean of TRUE/FALSE is a proportion |
# | [conditional probability](../../../glossary.md#conditional-probability) and [Bayes' theorem](../../../glossary.md#bayes-theorem) | picking rows that meet a condition |
# | [expected value](../../../glossary.md#expected-value), [variance](../../../glossary.md#variance), and why averaging works | running totals (`np.cumsum`) |
#
# **Where this fits.** F1 showed that a sample only approximates its
# [population](../../../glossary.md#population). To say how far off it can be we need probability: the rules of
# chance, [independence](../../../glossary.md#independence-of-observations) (which pseudoreplication breaks), conditional
# probability, and expected value and variance. F3 turns these rules into
# whole [distributions](../../../glossary.md#distribution).
#
# ## 0. Setup
#
# **What this cell does.** Loads the course helpers (explained in F1), creates
# `results/python/F2_probability_basics/` and fixes the random seed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("F2_probability_basics")
rng = np.random.default_rng(1)

# %% [markdown]
# ## 1. A probability is a long-run frequency
#
# "The probability of heads is 0.5" is a claim about what happens if you keep
# flipping, not about the next flip. If you repeat a process $n$ times and the
# [outcome](../../../glossary.md#outcome) $A$ happens $n_A$ times,
#
# $$P(A) \approx \frac{n_A}{n} \quad\text{for large } n, \qquad \sum_{\text{all outcomes } o} P(o) = 1$$
#
# where $P(A)$ is the probability of $A$, $n_A$ the number of times it happened
# in $n$ tries, and the second formula (eq. (0.5)) says the probabilities of all
# possible outcomes add up to 1.
#
# **What this cell does.** Flips a fair coin 20,000 times and prints the
# proportion of heads after 10, 100, ... flips.
# **Inputs:** 20,000 random 0s and 1s (1 = heads). **Output:** a table.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `flips[:n]` | `flips[1:n]` | the first `n` values (Python counts from 0, R from 1) |
# | `np.cumsum(x)` | `cumsum(x)` | running total: 1st, 1st+2nd, 1st+2nd+3rd, ... |
# | `np.arange(1, n + 1)` | `1:n` | the numbers 1, 2, ..., n |

# %%
flips = rng.integers(0, 2, 20_000)            # 0 = tails, 1 = heads
checkpoints = [10, 100, 1_000, 10_000, 20_000]
show_table(pd.DataFrame({"flips so far": checkpoints,
                         "proportion heads": [flips[:n].mean() for n in checkpoints]}), digits=4)

# %% [markdown]
# **What you see.** Early on the proportion can be far from 0.5; later it
# settles. A picture shows this better.
#
# **What this cell does.** Computes the running proportion after every flip for
# four separate sequences (running total of heads / flips so far) and plots them
# on a log scale so early and late flips both get room. **Output:** one figure.

# %%
fig, ax = plt.subplots()
for c in ["blue", "orange", "green", "purple"]:
    seq = rng.integers(0, 2, 20_000)
    running = np.cumsum(seq) / np.arange(1, seq.size + 1)
    ax.plot(np.arange(1, seq.size + 1), running, color=COLORS[c], lw=1)
ax.axhline(0.5, color=COLORS["red"], ls="--", lw=1.5)
ax.set_xscale("log"); ax.set_ylim(0, 1)
ax.set_xlabel("number of flips (log scale)"); ax.set_ylabel("proportion of heads so far")
ax.set_title("Four sequences of coin flips settle on P(heads) = 0.5")
show(fig, "long_run_frequency")

# %% [markdown]
# **What you see.** All four lines wander over the first 100 flips and then
# pinch together around 0.5: that value is the probability. It says nothing about
# the *next* flip. A probability describes a repeated process, never a single
# outcome, which is exactly what makes confidence intervals and p-values easy to
# misread (F5).
#
# ## 2. "Or" adds
#
# If two outcomes cannot happen together (a die cannot show 1 and 2 at once), the
# chance of one *or* the other is the sum (eq. (0.6)):
#
# $$P(A \text{ or } B) = P(A) + P(B) \qquad \text{(if } A, B \text{ cannot both happen)}$$
#
# where $A$ = "the die shows 1" and $B$ = "the die shows 2", each with
# probability $1/6 \approx 0.167$.
#
# **What this cell does.** Rolls a die 200,000 times and compares the rule with
# the simulated frequency. **Output:** three probabilities.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `die == 1` | `die == 1` | TRUE where the roll is 1, FALSE elsewhere |
# | `np.mean(die == 1)` | `mean(die == 1)` | TRUE counts as 1 and FALSE as 0, so this is the proportion |
# | `(die == 1) \| (die == 2)` | `(die == 1) \| (die == 2)` | TRUE if either is TRUE ("or") |

# %%
die = rng.integers(1, 7, 200_000)             # whole numbers 1 to 6
p1, p2 = np.mean(die == 1), np.mean(die == 2)
print(f"P(1) = {p1:.4f}   P(2) = {p2:.4f}")
print(f"P(1) + P(2)        = {p1 + p2:.4f}   <- the rule")
print(f"P(1 or 2) observed = {np.mean((die == 1) | (die == 2)):.4f}")

# %% [markdown]
# **What you see.** Both are about $2/6 = 0.333$. In the picture "1 or 2" is the
# two red bars together.
#
# **What this cell does.** Plots the proportion of the simulated die rolls
# that show each face, with faces 1 and 2 in red; the dotted line is the
# theoretical 1/6. **Input:** the rolls simulated above. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6, 3.2))
freq = [np.mean(die == k) for k in range(1, 7)]
ax.bar(range(1, 7), freq, color=[COLORS["red"]] * 2 + [COLORS["grey"]] * 4)
ax.axhline(1 / 6, color="black", ls=":", lw=1)
ax.set_xlabel("die shows"); ax.set_ylabel("proportion of rolls")
ax.set_title("P(1 or 2) = red + red = 1/6 + 1/6")
show(fig, "die")

# %% [markdown]
# ## 3. "And" multiplies, but only for independent events
#
# Two [events](../../../glossary.md#event) are **independent** when knowing one happened tells you nothing
# about the other. Then the chance of both is the product (eq. (0.7)):
#
# $$P(A \text{ and } B) = P(A) \times P(B) \qquad \text{(if } A, B \text{ are independent)}$$
#
# where $A$ = "coin 1 lands heads" and $B$ = "coin 2 lands heads".
#
# **What this cell does.** Flips two separate coins 200,000 times, and then two
# coins *welded together* (they always land the same way). Each coin on its own
# is fair in both cases. It compares the product rule with the observed chance
# of two heads. **Output:** a table, one row per pair.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `(a == 1) & (b == 1)` | `(a == 1) & (b == 1)` | TRUE only if both are TRUE ("and") |
# | `c = a` | `cc <- a` | a second name for the same values (so it always equals `a`) |

# %%
a = rng.integers(0, 2, 200_000)               # coin 1
b = rng.integers(0, 2, 200_000)               # coin 2, flipped separately
c = a                                         # "coin 3" welded to coin 1
rows = []
for name, x, y in [("two separate coins", a, b), ("two welded coins", a, c)]:
    rows.append({"pair": name, "P(first heads)": x.mean(), "P(second heads)": y.mean(),
                 "product rule": x.mean() * y.mean(),
                 "P(both heads) observed": np.mean((x == 1) & (y == 1))})
coins = pd.DataFrame(rows)
show_table(coins)

# %% [markdown]
# **What you see.** For separate coins the product (0.25) matches. For welded
# coins each coin is still fair, but two heads happen half the time, not a
# quarter: the rule is wrong by a factor of 2. The rule was never about the
# individual coins; it was about their **independence**.
#
# **What this cell does.** For each pair of coins in the table above, compares
# the product-rule prediction $P(A)P(B)$ with the observed proportion of
# double heads. **Output:** a two-panel figure.

# %%
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True)
for a_, (i, row) in zip(ax, coins.iterrows()):
    a_.bar(["product rule", "observed"], [row["product rule"], row["P(both heads) observed"]],
           color=[COLORS["grey"], COLORS["blue"] if i == 0 else COLORS["red"]])
    a_.set_title(row["pair"]); a_.set_ylim(0, 0.6)
ax[0].set_ylabel("P(both heads)")
show(fig, "independence")

# %% [markdown]
# ## 4. Independence at the scale of an experiment
#
# Scale the welded coins up to a real design. Two designs each produce 120
# numbers: **(a)** 120 independent measurements; **(b)** 6 mice x 20 cells, where
# the cells of one mouse share that mouse's level, so they are *not*
# independent. For (b), `stats.md` eq. (0.33) gives the variance of the mean:
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n m}\big[1 + (m - 1)\rho\big]$$
#
# where $n = 6$ mice, $m = 20$ cells per mouse, $\sigma^2$ the total variance of
# one measurement, and $\rho$ the
# [intraclass correlation](../../../glossary.md#intraclass-correlation): the
# share of the variance that is between mice. The naive formula $s/\sqrt{nm}$
# drops the bracket, which is the product rule used where independence fails.
#
# **What this cell does.** Repeats each design 4,000 times, keeps each
# experiment's mean, and records what $s/\sqrt{120}$ claims for design (b).
# **Inputs:** SD 1 between mice and SD 1 between cells ($\rho = 0.5$).
# **Output:** the true spread of the mean in each design and the naive claim.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `np.repeat(x, 20)` | `rep(x, each = 20)` | repeat each value 20 times: one mouse level per cell |
# | `for _ in range(REPS):` | `for (r in 1:REPS) {...}` | repeat an experiment `REPS` times |

# %%
N_MICE, N_CELLS, REPS = 6, 20, 4000
mean_a, mean_b, naive_b = [], [], []
for _ in range(REPS):
    mean_a.append(rng.normal(0, np.sqrt(2), N_MICE * N_CELLS).mean())   # same total variance, 2
    mouse = rng.normal(0, 1, N_MICE)                                   # one level per mouse
    cells = np.repeat(mouse, N_CELLS) + rng.normal(0, 1, N_MICE * N_CELLS)
    mean_b.append(cells.mean())
    naive_b.append(cells.std(ddof=1) / np.sqrt(N_MICE * N_CELLS))
rho = 1 / (1 + 1)
formula = np.sqrt(2 / (N_MICE * N_CELLS) * (1 + (N_CELLS - 1) * rho))
show_table(pd.DataFrame({
    "quantity": ["(a) 120 independent: true SD of the mean",
                 "(b) 6 mice x 20 cells: true SD of the mean",
                 "(b) what s / sqrt(120) claims", "(b) eq. (0.33)"],
    "value": [np.std(mean_a), np.std(mean_b), np.mean(naive_b), formula]}), digits=4)

# %% [markdown]
# **What you see.** Both designs have 120 rows, but the mean of (b) is about 3
# times more [variable](../../../glossary.md#variable), exactly as eq. (0.33) predicts, and the naive formula
# reports the precision of (a) for data from (b).
#
# **What this cell does.** Overlays the [histograms](../../../glossary.md#histogram) of experiment means from
# the two designs simulated above, (a) 120 independent values and (b) 6 mice x
# 20 cells, and draws the 95% range that the naive formula (treating all 120
# values as independent) claims for (b). **Output:** a figure.

# %%
fig, ax = plt.subplots()
bins = np.linspace(-1.6, 1.6, 60)
ax.hist(mean_a, bins=bins, color=COLORS["blue"], alpha=0.6, label="(a) 120 independent")
ax.hist(mean_b, bins=bins, color=COLORS["red"], alpha=0.5, label="(b) 6 mice x 20 cells")
nb = np.mean(naive_b)
ax.annotate("", xy=(1.96 * nb, 330), xytext=(-1.96 * nb, 330),
            arrowprops=dict(arrowstyle="<->", color="black"))
ax.text(0, 345, "what the naive 95% range claims for (b)", ha="center", fontsize=9)
ax.set_ylim(0, 400)
ax.set_xlabel("mean of one experiment"); ax.set_ylabel("experiments (of 4000)")
ax.set_title("Same number of rows, very different uncertainty")
ax.legend(loc="upper left")
show(fig, "pseudoreplication")

# %% [markdown]
# **What you see.** The blue histogram (independent data) is narrow; the red one
# (clustered data) is about three times wider. The arrow is the range the naive
# formula would report for red: it fits blue, not red. This is
# [pseudoreplication](../../../glossary.md#pseudoreplication); in exercise E1 it
# turns $p = 0.06$ into $p = 2 \times 10^{-12}$.
#
# ## 5. Conditional probability: $P(A \mid B)$ is not $P(B \mid A)$
#
# $P(A \mid B)$, "the probability of $A$ given $B$", is the probability of $A$
# among only the cases where $B$ happened (eq. (0.8)). Turning it around needs
# **Bayes' theorem** (eq. (0.9)):
#
# $$P(A \mid B) = \frac{P(A \text{ and } B)}{P(B)}, \qquad
# P(A \mid B) = \frac{P(B \mid A)\,P(A)}{P(B)}$$
#
# where $P(A \text{ and } B)$ is the chance both happen and $P(B)$ the overall
# chance of $B$. In a screening test $A$ = "has the disease", $B$ = "tests
# positive"; $P(B \mid A)$ is the **sensitivity**, $P(A)$ the **prevalence**, and
# $P(A \mid B)$ is what a patient with a positive result wants to know.
#
# **What this cell does.** Simulates one million people, 1% with the disease, and
# a test that is 99% sensitive and 95% specific (5% of healthy people test
# positive). It computes both conditional probabilities by selecting rows.
# **Output:** a 2 x 2 table of counts and two probabilities.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `rng.random(N) < 0.01` | `runif(N) < 0.01` | TRUE for about 1% of the N people |
# | `np.where(cond, x, y)` | `ifelse(cond, x, y)` | take `x` where `cond` is TRUE, else `y` |
# | `positive[diseased]` | `positive[diseased]` | only the rows where `diseased` is TRUE |
# | `pd.crosstab(a, b)` | `table(a, b)` | count every combination of two variables |

# %%
N = 1_000_000
PREVALENCE, SENSITIVITY, SPECIFICITY = 0.01, 0.99, 0.95
diseased = rng.random(N) < PREVALENCE
positive = np.where(diseased, rng.random(N) < SENSITIVITY,        # sick: positive 99% of the time
                              rng.random(N) < 1 - SPECIFICITY)    # healthy: positive 5% of the time
print(pd.crosstab(pd.Series(diseased, name="diseased"), pd.Series(positive, name="test positive")))
p_pos_given_dis = positive[diseased].mean()
p_dis_given_pos = diseased[positive].mean()
print(f"\nP(test positive | diseased) = {p_pos_given_dis:.3f}   (sensitivity)")
print(f"P(diseased | test positive) = {p_dis_given_pos:.3f}   <- what a patient wants to know")

# %% [markdown]
# **What you see.** The test catches 99% of sick people, yet only about 17% of
# positives are real. Bayes gives the same number:
# $0.99 \times 0.01 / (0.99 \times 0.01 + 0.05 \times 0.99) = 0.167$. Healthy
# people outnumber sick ones 99 to 1, so a 5% false-positive *rate* produces
# many more false positives than true ones:
#
# **What this cell does.** Counts the true positives (ill and test positive)
# and false positives (healthy and test positive) in the simulated screen and
# draws them as bars; the title computes $P(\text{diseased} \mid
# \text{positive}) = \text{TP}/(\text{TP}+\text{FP})$. **Output:** a figure.

# %%
tp = int((positive & diseased).sum()); fp = int((positive & ~diseased).sum())
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.bar(["true positives\n(ill)", "false positives\n(healthy)"], [tp, fp],
       color=[COLORS["green"], COLORS["red"]])
for x_, v in enumerate([tp, fp]):
    ax.text(x_, v + 800, f"{v:,}", ha="center")
ax.set_ylim(0, fp * 1.2); ax.set_ylabel("people with a positive test")
ax.set_title(f"P(diseased | positive) = {tp:,} / {tp + fp:,} = {tp / (tp + fp):.2f}")
show(fig, "screening")

# %% [markdown]
# This asymmetry is the p-value mistake (F5): a p-value is
# $P(\text{data this extreme} \mid \text{no effect})$, but people read it as
# $P(\text{no effect} \mid \text{data this extreme})$. Those are as different as
# 0.99 and 0.17.
#
# ## 6. Expected value and variance
#
# Two numbers summarise a random quantity $X$ (eqs. (0.10)-(0.13)):
#
# $$E[X] = \mu, \qquad \operatorname{Var}(X) = E\big[(X - \mu)^2\big] = \sigma^2, \qquad \sigma = \sqrt{\operatorname{Var}(X)}$$
#
# where $E[\cdot]$ is the [expected value](../../../glossary.md#expected-value)
# (the long-run average), $\mu$ the mean, $\operatorname{Var}(X)$ the variance
# (the long-run average *squared* distance from $\mu$) and $\sigma$ the
# [standard deviation](../../../glossary.md#standard-deviation) in the original
# units.
#
# **What this cell does.** Draws 500,000 values with $\mu = 10$, $\sigma = 3$ and
# computes three "average distances" from the mean, to show why variance
# squares them. **Output:** a table.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `x - MU` | `x - MU` | subtract from every value at once (no loop needed) |
# | `np.abs(x)` | `abs(x)` | absolute value |
# | `x ** 2` | `x^2` | square every value |

# %%
MU, SIGMA = 10.0, 3.0
x = rng.normal(MU, SIGMA, 500_000)
show_table(pd.DataFrame({
    "average of": ["(X - mu)", "|X - mu|", "(X - mu)^2  = variance", "sqrt of the variance = SD"],
    "value": [np.mean(x - MU), np.mean(np.abs(x - MU)), np.mean((x - MU) ** 2),
              np.sqrt(np.mean((x - MU) ** 2))]}), digits=4)

# %% [markdown]
# **What you see.** The plain average distance is 0 (positive and negative
# distances cancel). The squared distance gives the variance, 9; its square root,
# 3, is the SD. For a bell-shaped variable about 68% of values lie within 1 SD
# and 95% within 2 SD:
#
# **What this cell does.** Draws the histogram of the simulated values (mean
# 10, SD 3) and colours those within 1 SD and within 2 SD of the mean; the
# legend gives the fraction inside each band. **Output:** a figure.

# %%
fig, ax = plt.subplots()
bins = np.linspace(-2, 22, 80)
ax.hist(x, bins=bins, color=COLORS["grey"], alpha=0.35)
ax.hist(x[np.abs(x - MU) < 2 * SIGMA], bins=bins, color=COLORS["orange"], alpha=0.5,
        label=f"within 2 SD: {np.mean(np.abs(x - MU) < 2 * SIGMA):.1%}")
ax.hist(x[np.abs(x - MU) < SIGMA], bins=bins, color=COLORS["red"], alpha=0.6,
        label=f"within 1 SD: {np.mean(np.abs(x - MU) < SIGMA):.1%}")
ax.set_xlabel("x"); ax.set_ylabel("count"); ax.legend()
ax.set_title("mu = 10, sigma = 3")
show(fig, "sd_bands")

# %% [markdown]
# ## 7. Variances add, for independent things; so averaging works
#
# The variance of a sum has a covariance term (eq. (0.15)):
#
# $$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y) + 2\operatorname{Cov}(X, Y)$$
#
# where $\operatorname{Cov}(X, Y)$, the [covariance](../../../glossary.md#covariance)
# (eq. (0.16)), is 0 when $X$ and $Y$ are independent. Averaging $n$ independent
# values then divides the variance by $n$ (eqs. (0.27)-(0.28)):
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar Y) = \frac{\sigma}{\sqrt n}$$
#
# where $\bar Y$ is the average of $n$ values each with SD $\sigma$, and SE the
# [standard error](../../../glossary.md#standard-error).
#
# **What this cell does.** Checks the sum rule for an independent pair and a
# perfectly dependent pair ($Z$ is a copy of $X$); then averages $k$ independent
# values 20,000 times for each $k$ and compares the SD of the averages with
# $1/\sqrt k$. **Output:** two tables.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `x.var()` | `var(x)` | the variance |
# | `rng.normal(0, 1, (20000, k)).mean(axis=1)` | `rowMeans(matrix(rnorm(20000 * k), ncol = k))` | 20,000 averages of `k` values each (one per row) |

# %%
X = rng.normal(0, 1, 200_000); Y = rng.normal(0, 1, 200_000); Z = X.copy()
show_table(pd.DataFrame({"pair": ["X, Y independent", "X, Z identical"],
                         "Var(X) + Var(second)": [X.var() + Y.var(), X.var() + Z.var()],
                         "Var(X + second) observed": [(X + Y).var(), (X + Z).var()]}))
ks = [1, 4, 16, 64, 256]
sd_avg = [rng.normal(0, 1, (20_000, k)).mean(axis=1).std() for k in ks]
show_table(pd.DataFrame({"k values averaged": ks, "SD of the average": sd_avg,
                         "sigma / sqrt(k)": [1 / np.sqrt(k) for k in ks]}), digits=4)

# %% [markdown]
# **What you see.** Independent: the variances add (1 + 1 = 2). Identical: the
# sum has variance 4, the extra 2 being the covariance term. In the second table
# the SD of an average matches $1/\sqrt k$; on log-log axes that is a straight
# line:
#
# **What this cell does.** Plots the simulated SD of an average of $k$ values
# (red dots, computed above) against $k$, with the theoretical curve
# $\sigma/\sqrt{k}$ (blue). Both axes are logarithmic, so the curve becomes a
# straight line. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(ks, sd_avg, "o", color=COLORS["red"], ms=8, label="simulated SD of the average")
kk = np.logspace(0, np.log10(256), 50)
ax.plot(kk, 1 / np.sqrt(kk), color=COLORS["blue"], label="sigma / sqrt(k)")
ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
ax.set_xlabel("k values averaged"); ax.set_ylabel("SD of the average")
ax.set_title("Quadruple the sample, halve the standard error")
ax.legend()
show(fig, "se_vs_n")

# %% [markdown]
# To halve your uncertainty you must **quadruple** your sample, and the rule
# needs **independence**: 20 cells from each of 6 mice do not divide the
# variance by 120 (section 4).
#
# # Problems
#
# Replace every `___` and run the cell; the solution is commented out
# below each problem.
#
# ## Problem 1: The same test in a different population
#
# The screening figure showed most positives are false at 1% prevalence. Tests
# are often moved from the general population to a high-risk clinic.
#
# **Your task.** Compute $P(\text{diseased} \mid \text{positive})$ for several
# prevalences with the same test (99% sensitive, 95% specific), and plot it.
#
# **Hints.** Reuse the two lines that made `diseased` and `positive` in section
# 5, with `prev` in place of 0.01. $P(\text{diseased} \mid \text{positive})$ is
# the proportion of `dis` among rows where `pos` is TRUE.
#
# **What you should see.** The sensitivity column never moves; the last column
# climbs from near 0 to near 1.

# %%
with exercise():
    rows = []
    for prev in [0.001, 0.01, 0.1, 0.3, 0.6]:
        dis = rng.random(400_000) < ___
        pos = np.where(dis, rng.random(400_000) < 0.99, rng.random(400_000) < 0.05)
        rows.append({"prevalence": prev, "P(pos | diseased)": pos[dis].mean(),
                     "P(diseased | pos)": ___})
    ppv = pd.DataFrame(rows)
    show_table(ppv)
    fig, ax = plt.subplots(figsize=(6, 3.4))
    ax.plot(ppv["prevalence"], ppv["P(diseased | pos)"], "o-", color=COLORS["red"])
    ax.set_xscale("log"); ax.set_xlabel("prevalence"); ax.set_ylabel("P(diseased | positive)")
    ax.set_title("Same test, different populations")
    show(fig, "problem1_prevalence")
## SOLUTION (uncomment to check)
# rows = []
# for prev in [0.001, 0.01, 0.1, 0.3, 0.6]:
#     dis = rng.random(400_000) < prev
#     pos = np.where(dis, rng.random(400_000) < 0.99, rng.random(400_000) < 0.05)
#     rows.append({"prevalence": prev, "P(pos | diseased)": pos[dis].mean(),
#                  "P(diseased | pos)": dis[pos].mean()})
# ppv = pd.DataFrame(rows)
# show_table(ppv)
# fig, ax = plt.subplots(figsize=(6, 3.4))
# ax.plot(ppv["prevalence"], ppv["P(diseased | pos)"], "o-", color=COLORS["red"])
# ax.set_xscale("log"); ax.set_xlabel("prevalence"); ax.set_ylabel("P(diseased | positive)")
# ax.set_title("Same test, different populations")
# show(fig, "problem1_prevalence")

# %% [markdown]
# **Explanation.** The test has not changed, so $P(\text{positive} \mid
# \text{diseased})$ stays 0.99. What changes is how plausible the disease was
# *before* testing: at 0.1% prevalence a positive is almost always false, at 60%
# almost always real. That is Bayes' theorem, and it is why $p = 0.04$ means
# something different for a pre-registered hypothesis than for the 500th gene
# you looked at (Topic 8).
#
# ## Problem 2: How much does dependence cost?
#
# Section 4 used one strength of mouse effect. Now vary it.
#
# **Your task.** For each mouse SD, simulate 2,000 experiments of 6 mice x 20
# cells and compare the true SD of the mean with the naive $s/\sqrt{120}$.
#
# **Hints.** Mouse levels: `rng.normal(0, sd_mouse, 6)`.
# Naive SE of one experiment: sample SD divided by $\sqrt{120}$
# (`y.std(ddof=1) / np.sqrt(120)`).
#
# **What you should see.** Ratio 1 with no mouse effect; about 4 with mouse SD
# 1.5, matching $\sqrt{1 + (m - 1)\rho}$ with $m = 20$.

# %%
with exercise():
    rows = []
    for sd_mouse in [0.0, 0.3, 0.7, 1.5]:
        truth, naive = [], []
        for _ in range(2000):
            mouse = rng.normal(0, ___, 6)
            y = np.repeat(mouse, 20) + rng.normal(0, 1, 120)
            truth.append(y.mean())
            naive.append(___)
        rho = sd_mouse ** 2 / (sd_mouse ** 2 + 1)
        rows.append({"mouse SD": sd_mouse, "ICC rho": rho, "true SD of mean": np.std(truth),
                     "naive s/sqrt(120)": np.mean(naive),
                     "too small by": np.std(truth) / np.mean(naive),
                     "sqrt(1 + 19 rho)": np.sqrt(1 + 19 * rho)})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for sd_mouse in [0.0, 0.3, 0.7, 1.5]:
#     truth, naive = [], []
#     for _ in range(2000):
#         mouse = rng.normal(0, sd_mouse, 6)
#         y = np.repeat(mouse, 20) + rng.normal(0, 1, 120)
#         truth.append(y.mean())
#         naive.append(y.std(ddof=1) / np.sqrt(120))
#     rho = sd_mouse ** 2 / (sd_mouse ** 2 + 1)
#     rows.append({"mouse SD": sd_mouse, "ICC rho": rho, "true SD of mean": np.std(truth),
#                  "naive s/sqrt(120)": np.mean(naive),
#                  "too small by": np.std(truth) / np.mean(naive),
#                  "sqrt(1 + 19 rho)": np.sqrt(1 + 19 * rho)})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** With $\rho = 0$ the cells really are independent and the
# naive formula is right. As $\rho$ grows the "too small by" column follows
# $\sqrt{1 + (m - 1)\rho}$, the square root of the
# [design effect](../../../glossary.md#design-effect) (Topic 1, eq. (1.8)). Even
# $\rho = 0.08$ costs a factor of 1.5. The fix is to analyse at the level of the
# [unit](../../../glossary.md#unit) (F1, problem 3) or model the grouping with a
# [mixed model](../../../glossary.md#mixed-model) (Topic 14).
#
# ## Problem 3: Does the 68-95 rule survive skew?
#
# Gene expression and concentrations are usually right-skewed. Here is such a
# variable:
#
# **What this cell does.** Draws 200,000 values from a [log-normal](../../../glossary.md#log-normal-distribution)
# distribution, a right-skewed shape typical of expression data, and marks the
# mean and the [median](../../../glossary.md#median). **Output:** a figure.

# %%
skewed = rng.lognormal(np.log(100), 0.9, 200_000)
fig, ax = plt.subplots()
ax.hist(skewed[skewed < 800], bins=80, color=COLORS["purple"], alpha=0.7)
ax.axvline(skewed.mean(), color=COLORS["red"], lw=2, label=f"mean {skewed.mean():.0f}")
ax.axvline(np.median(skewed), color=COLORS["orange"], lw=2, ls="--", label=f"median {np.median(skewed):.0f}")
ax.set_xlabel("expression"); ax.set_ylabel("count"); ax.legend()
ax.set_title("A right-skewed variable (log-normal)")
show(fig, "skewed")

# %% [markdown]
# **Your task.** For the [skewed](../../../glossary.md#skewness) variable and its logarithm, compute the fraction
# within 1 SD and 2 SD of the mean, and the fraction below the mean.
#
# **Hint.** "Within 1 SD" is `np.abs(v - m) < sd`; its mean is
# the fraction. "Below the mean" is `v < m`.
#
# **What you should see.** Raw: more than 68% within 1 SD and about two thirds
# below the mean. Logged: 68%, 95% and 50%.

# %%
with exercise():
    rows = []
    for name, v in [("skewed", skewed), ("log(skewed)", np.log(skewed))]:
        m, sd = v.mean(), v.std()
        rows.append({"variable": name, "within 1 SD": np.mean(np.abs(v - m) < ___),
                     "within 2 SD": np.mean(np.abs(v - m) < 2 * sd),
                     "below the mean": np.mean(___)})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for name, v in [("skewed", skewed), ("log(skewed)", np.log(skewed))]:
#     m, sd = v.mean(), v.std()
#     rows.append({"variable": name, "within 1 SD": np.mean(np.abs(v - m) < sd),
#                  "within 2 SD": np.mean(np.abs(v - m) < 2 * sd),
#                  "below the mean": np.mean(v < m)})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** On the raw scale about two thirds of values sit *below* the
# mean: a few huge values drag the mean above the typical value. Taking logs
# turns multiplicative, skewed variation into additive, symmetric variation, and
# the rule works again. This is why expression and concentrations are analysed on
# a [log scale](../../../glossary.md#log-transform) (Topic 2).
#
# ## What to take away
#
# 1. A probability is a **long-run frequency** of a repeated process.
# 2. "Or" adds; "and" multiplies **only under independence**.
# 3. **Independence is the assumption biology breaks**: clustered measurements
#    make the naive SE too small by $\sqrt{1 + (m - 1)\rho}$.
# 4. $P(A \mid B) \neq P(B \mid A)$: the p-value misreading, and why a
#    99%-sensitive test can give mostly false positives.
# 5. Variance is the average **squared** distance from the mean; SD is its root.
# 6. Variances **add for independent things**, so $\mathrm{SE} = \sigma/\sqrt n$.
#
# **Next:** [F3 Distributions](F3_distributions.ipynb).
