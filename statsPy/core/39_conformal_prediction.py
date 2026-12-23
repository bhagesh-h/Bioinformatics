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
# # Module 39: Conformal prediction and distribution-free uncertainty
#
# **Curriculum link:** Topic 39, equations (39.1)-(39.6)
# ([Topic 39](../../../docs/topics/topic-39-conformal-prediction-and-distribution-free-uncertainty.md))
# **Assumes:** `31`.
# **Reading order:** step 46 of 74, about 90 minutes.
#
# **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 31 trained models that predict and measured how good they are *on average*. Module 11 put an interval around a prediction. But that interval was right
# only if the model was right: a straight line, and the same noise everywhere.
#
# A doctor has one patient and one prediction, for example 5.2. **How far can the truth be from 5.2?** We want an answer that holds even if the model is wrong. This sounds impossible.
# It needs only one simple idea: look at how wrong the model was for other patients that it had never seen.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | an interval around any model, eqs. (39.1)-(39.3) | sorting the errors |
# | why the rank is $(n+1)(1-\alpha)$ | repeated calibration in a loop |
# | what the promise does not say | coverage in groups |
# | intervals that follow the noise, eq. (39.4) | [quantiles](../../../docs/terms/quantile.md) of the nearest neighbours |
# | sets of possible labels, eq. (39.5) | tables of True and False |
# | new patients that differ from the old ones, eqs. (39.5a)-(39.6) | weighted quantiles |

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

course.setup("39_conformal_prediction")
rng = np.random.default_rng(39)

# %% [markdown]
# ## 1. A wrong model with an honest interval
#
# We predict the response $y$ of a patient from a marker $x$. The true relation is a curve, and the noise grows with $x$. We fit a straight line. This model is wrong, and we do it on purpose.
#
# **Split [conformal prediction](../../../docs/terms/conformal-prediction.md)** needs three steps:
#
# 1. Train the model $\hat f$ on one group of patients.
# 2. Take a second group of $n$ patients, the **calibration set**. For each one compute how wrong the model is (eq. (39.1)). This number is the **score**:
#
# $$s_i = |y_i - \hat f(x_i)|$$
#
# 3. Sort the scores and take the one with this rank (eq. (39.2)):
#
# $$\hat q = \text{the } \lceil (n+1)(1-\alpha) \rceil\text{-th smallest score}$$
#
# where $1-\alpha$ is the coverage that we want, here 0.9, and $\lceil\ \rceil$ means "round up". The interval for a new patient is $\hat f(x) \pm \hat q$.

# %%
# Saved in the course library as biostat/prediction.py
def conformal_threshold(scores, alpha=0.1):
    """The ceil((n + 1)(1 - alpha))-th smallest score (eq. (39.2)); infinite if there are too few scores."""
    rank = int(np.ceil(round((len(scores) + 1) * (1 - alpha), 9)))
    return np.inf if rank > len(scores) else np.sort(scores)[rank - 1]


# %%
from biostat import prediction

def new_patients(n):
    x = rng.uniform(0, 3, n)
    return x, 2 * np.sin(2 * x) + x + rng.normal(0, 0.2 + 0.4 * x)

x_train, y_train = new_patients(3000)
x_cal, y_cal = new_patients(1000)
x_new, y_new = new_patients(3000)

line = np.polyfit(x_train, y_train, 1)
predict = lambda x: np.polyval(line, x)
q = prediction.conformal_threshold(np.abs(y_cal - predict(x_cal)))
inside = np.abs(y_new - predict(x_new)) <= q
print(f"threshold {q:.2f}, new patients inside the interval: {inside.mean():.1%}")

fig, ax = plt.subplots(figsize=(7.5, 4.4))
grid = np.linspace(0, 3, 100)
ax.scatter(x_new[inside], y_new[inside], s=5, color="grey", alpha=0.6, label="inside")
ax.scatter(x_new[~inside], y_new[~inside], s=8, color=plots.PALETTE["red"], label="outside")
ax.plot(grid, predict(grid), color="black", label="the model")
ax.fill_between(grid, predict(grid) - q, predict(grid) + q, color=plots.PALETTE["blue"], alpha=0.2, label="90% interval")
ax.set_xlabel("marker x")
ax.set_ylabel("response y")
ax.legend(fontsize=9)
course.show(fig, "wrong_model")

# %% [markdown]
# **What you see.** The line misses the curve. Still, about 90% of the new patients are inside the interval.
#
# **Why does this work?** A new patient comes from the same population as the calibration patients. So the new score can take any rank among the old ones, and each rank is equally likely. In 9 of 10 cases it is not among the
# largest 10%. We used nothing about the model or the shape of the data. This gives the promise (eq. (39.3))
#
# $$\Pr(\text{new } y \text{ is inside the interval}) \ge 1-\alpha$$
#
# for any model and any distribution, also with few patients (Lei et al. 2018). The price of a bad model is a wide interval, not a false one.

# %% [markdown]
# ### Example 1: An interval by hand
#
# **Goal.** Nine calibration errors are 0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5 and 0.8. The model predicts 5. What is the 80% interval?

# %%
threshold = prediction.conformal_threshold([0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8], alpha=0.2)
print(f"threshold {threshold}, interval {5 - threshold:.1f} to {5 + threshold:.1f}")

# %% [markdown]
# **What you see.** 3.9 to 6.1.
#
# **Why.** The rank is $(9+1) \times 0.8 = 8$. The eighth of the nine sorted errors is 1.1.

# %% [markdown]
# ### Example 2: How many calibration patients do I need?
#
# **Goal.** Find the smallest $n$ for a 90%, a 95% and a 99% interval. The rank must not be larger than $n$.

# %%
for alpha in [0.10, 0.05, 0.01]:
    n = next(n for n in range(1, 1000) if np.isfinite(prediction.conformal_threshold(np.arange(n), alpha)))
    print(f"{1 - alpha:.0%} interval: at least {n} patients")

# %% [markdown]
# **What you see.** 9, 19 and 99.
#
# **Why.** With 8 patients the new one is the most extreme of nine in 1 of 9 cases. This is more than 10%, so no finite interval can promise 90%. The function then returns infinity, which is the honest answer.

# %% [markdown]
# ## 2. Why n + 1 and not n?
#
# It is tempting to take simply the 90% quantile of the scores. We compare the two rules for small calibration sets. Each is repeated 2,000 times.

# %%
def average_coverage(n):
    results = np.empty((2000, 2))
    for i in range(2000):
        x, y = new_patients(n)
        scores = np.abs(y - predict(x))
        x, y = new_patients(100)
        errors = np.abs(y - predict(x))
        results[i] = np.mean(errors <= prediction.conformal_threshold(scores)), np.mean(errors <= np.quantile(scores, 0.9))
    return results.mean(axis=0)

sizes = [10, 20, 50, 100]
coverage = pd.DataFrame([average_coverage(n) for n in sizes], index=[f"{n} patients" for n in sizes], columns=["rank (n+1)(1-alpha)", "plain 90% quantile"])
course.show_table(coverage, digits=3)

fig, ax = plt.subplots(figsize=(7, 3.8))
for name, colour in zip(coverage.columns, ["blue", "red"]):
    ax.plot(range(4), coverage[name], "o-", color=plots.PALETTE[colour], label=name)
ax.axhline(0.9, color="black", ls="--", label="promised: 90%")
ax.set_xticks(range(4), sizes)
ax.set_ylim(0.75, 0.96)
ax.set_xlabel("calibration patients")
ax.set_ylabel("new patients inside")
ax.legend()
course.show(fig, "small_calibration_sets")

# %% [markdown]
# **What you see.** The plain quantile covers too little. With 10 patients it reaches only 83%. The rank with $n+1$ keeps the promise at every size, because it counts the new patient too.

# %% [markdown]
# ## 3. What the promise does not say
#
# The promise is about the *average* patient. Look again at the red points in the first figure: they are not spread evenly. We count the coverage in six groups of $x$.

# %%
edges = np.linspace(0, 3, 7)
group = np.digitize(x_new, edges[1:-1])
labels = [f"{low:.1f}-{high:.1f}" for low, high in zip(edges[:-1], edges[1:])]
by_group = np.array([inside[group == g].mean() for g in range(6)])

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.bar(labels, by_group, color=plots.PALETTE["blue"])
ax.axhline(0.9, color="black", ls="--", label="promised on average: 90%")
ax.set_ylim(0, 1.2)
ax.set_xlabel("marker x")
ax.set_ylabel("new patients inside")
ax.legend(loc="upper right")
course.show(fig, "coverage_by_group")
print("coverage by group:", by_group.round(2))

# %% [markdown]
# **What you see.** Where the noise is small, about 95% are inside. In the two groups with the most noise it is only about 80%. For a patient in such a group, the "90% interval" is not a 90% interval.
#
# Can a better method promise 90% for every single patient? No. Barber et al. (2021) write that such an exact promise is impossible without assumptions about the data. But we can come closer.

# %% [markdown]
# ## 4. Intervals that follow the noise
#
# The interval in section 1 has the same width everywhere. Instead, we let the model predict two values: a low one that 5% of similar patients are below, and a high one that 5% are above. Then we calibrate this
# band. The score says how far a patient is outside the band. It is negative for a patient inside (eq. (39.4)):
#
# $$s_i = \max\big(\hat q_{\text{low}}(x_i) - y_i,\ \ y_i - \hat q_{\text{high}}(x_i)\big)$$
#
# where $\hat q_{\text{low}}$ and $\hat q_{\text{high}}$ are the two predicted quantiles. The band is moved outwards on both sides by the threshold of eq. (39.2). This is **conformalised quantile regression** (CQR; Romano et al. 2019).
# Our simple model takes the quantiles of the 100 training patients with the most similar $x$.

# %%
def band(x):
    """5% and 95% quantile of y among the 100 training patients nearest to each x."""
    nearest = np.argsort(np.abs(x_train[None, :] - np.asarray(x)[:, None]), axis=1)[:, :100]
    return np.quantile(y_train[nearest], [0.05, 0.95], axis=1)

low, high = band(x_cal)
shift = prediction.conformal_threshold(np.maximum(low - y_cal, y_cal - high))
low, high = band(x_new)
inside_cqr = (y_new >= low - shift) & (y_new <= high + shift)
by_group_cqr = np.array([inside_cqr[group == g].mean() for g in range(6)])
print(f"new patients inside: {inside_cqr.mean():.1%}")
print("coverage by group:", by_group_cqr.round(2))
print(f"average width: same width {2 * q:.2f}, following the noise {np.mean(high - low + 2 * shift):.2f}")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
order = np.argsort(x_new)
axes[0].scatter(x_new[inside_cqr], y_new[inside_cqr], s=5, color="grey", alpha=0.6, label="inside")
axes[0].scatter(x_new[~inside_cqr], y_new[~inside_cqr], s=8, color=plots.PALETTE["red"], label="outside")
axes[0].fill_between(x_new[order], (low - shift)[order], (high + shift)[order], color=plots.PALETTE["green"], alpha=0.25, label="90% interval")
axes[0].set_xlabel("marker x")
axes[0].set_ylabel("response y")
axes[0].legend(fontsize=9)
axes[1].bar(np.arange(6) - 0.2, by_group, 0.4, color=plots.PALETTE["blue"], label="same width")
axes[1].bar(np.arange(6) + 0.2, by_group_cqr, 0.4, color=plots.PALETTE["green"], label="following the noise")
axes[1].axhline(0.9, color="black", ls="--")
axes[1].set_xticks(range(6), labels)
axes[1].set_ylim(0, 1.25)
axes[1].set_xlabel("marker x")
axes[1].set_ylabel("new patients inside")
axes[1].legend(ncol=2, loc="upper right")
course.show(fig, "following_the_noise")

# %% [markdown]
# **What you see.** The band is narrow where patients are similar and wide where they differ. The coverage is now near 90% in every group, and the intervals are shorter on average. Romano et al. (2019) also found
# shorter intervals on real datasets.

# %% [markdown]
# ## 5. Labels instead of numbers
#
# A classifier gives each cell a probability for each cell type. We want a *set* of labels that contains the true one with 90% probability. The score of a calibration cell is one minus the probability of its true type. The set for a new cell is
# (eq. (39.5))
#
# $$\hat C(x) = \{\,y:\ 1-\hat\pi_y(x) \le \hat q\,\}$$
#
# where $\hat\pi_y(x)$ is the predicted probability of type $y$. In words: all labels that are not too surprising.

# %%
types = np.array(["T cell", "NK cell", "B cell"])
centres = np.array([[0, 0], [1.5, 0], [0.75, 1.3]])

def new_cells(n):
    label = rng.integers(0, 3, n)
    return centres[label] + rng.normal(0, 0.6, (n, 2)), label

cells_train, label_train = new_cells(600)
means = np.array([cells_train[label_train == t].mean(axis=0) for t in range(3)])

def distances(cells):
    return np.sqrt(((cells[:, None, :] - means[None, :, :])**2).sum(axis=2))

def probabilities(cells):
    likelihood = np.exp(-distances(cells)**2 / (2 * 0.6**2))
    return likelihood / likelihood.sum(axis=1, keepdims=True)

cells_cal, label_cal = new_cells(1000)
cells_new, label_new = new_cells(2000)
q_label = prediction.conformal_threshold(1 - probabilities(cells_cal)[np.arange(1000), label_cal])
sets = 1 - probabilities(cells_new) <= q_label                             # one row per cell, one column per type
size = sets.sum(axis=1)
print(f"a label enters the set if its probability is at least {1 - q_label:.2f}")
print(f"the true type is in the set for {sets[np.arange(2000), label_new].mean():.1%} of the cells")
print("cells by number of labels:", {k: f"{np.mean(size == k):.0%}" for k in range(4) if np.any(size == k)})

fig, ax = plt.subplots(figsize=(6.8, 4.8))
for k, colour in [(1, "light"), (2, "orange"), (3, "red")]:
    if np.any(size == k):
        ax.scatter(cells_new[size == k, 0], cells_new[size == k, 1], s=9, color=plots.PALETTE[colour], label=f"{k} label{'s' if k > 1 else ''}")
for t in range(3):
    ax.text(*centres[t], types[t], ha="center", weight="bold")
ax.set_xlabel("marker 1")
ax.set_ylabel("marker 2")
ax.legend()
course.show(fig, "prediction_sets")

# %% [markdown]
# **What you see.** Most cells get one label. Cells between two types get two, and a few in the middle get all three. "T cell or NK cell" is an honest answer. A single label would hide the doubt.

# %% [markdown]
# ### Example 3: Which labels enter the set?
#
# **Goal.** A cell has the probabilities 0.6 (T cell), 0.3 (NK cell) and 0.1 (B cell). The threshold is 0.75.

# %%
print([name for name, p in [("T cell", 0.6), ("NK cell", 0.3), ("B cell", 0.1)] if 1 - p <= 0.75])

# %% [markdown]
# **What you see.** T cell and NK cell.
#
# **Why.** A label needs a probability of at least $1 - 0.75 = 0.25$.

# %% [markdown]
# ### A cell type that the model has never seen
#
# Many people think that an unknown kind of cell gets an empty set or a large one. We test it. We add 500 macrophages, which were not in the training data. They lie far to the right. We also try a second score: the distance
# to the nearest known type.

# %%
macrophages = np.array([4, 0.2]) + rng.normal(0, 0.6, (500, 2))
sets_unknown = 1 - probabilities(macrophages) <= q_label
print(f"macrophages with exactly one label: {np.mean(sets_unknown.sum(axis=1) == 1):.0%}, called NK cell: {np.mean(sets_unknown[:, 1]):.0%}")

q_distance = prediction.conformal_threshold(distances(cells_cal).min(axis=1), alpha=0.01)
print(f"too far from every known type: {np.mean(distances(cells_new).min(axis=1) > q_distance):.1%} of the known cells, {np.mean(distances(macrophages).min(axis=1) > q_distance):.0%} of the macrophages")

fig, ax = plt.subplots(figsize=(8, 3.8))
bins = np.linspace(0, 5, 60)
ax.hist(distances(cells_new).min(axis=1), bins, density=True, color=plots.PALETTE["blue"], alpha=0.6, label="known types")
ax.hist(distances(macrophages).min(axis=1), bins, density=True, color=plots.PALETTE["red"], alpha=0.6, label="macrophages")
ax.axvline(q_distance, color="black", ls="--", label="99% of the known cells are below")
ax.set_xlabel("distance to the nearest known type")
ax.set_ylabel("density")
ax.legend()
course.show(fig, "unknown_type")

# %% [markdown]
# **What you see.** Almost every macrophage gets one label with full confidence: "NK cell". This is wrong.
#
# **Why.** The probabilities only compare the known types with each other. "NK cell" is far away, but the other two are even farther. A small set means "one known type is much more likely than the others". It does not mean "I know this
# cell". The distance score asks the right question, and marks the macrophages as unknown.

# %% [markdown]
# ## 6. When the new patients are different
#
# Everything above needs one condition: calibration patients and new patients are like draws from the same bag, in any order (eq. (39.5a)). This is called **exchangeability**. Now the model moves to a hospital with sicker patients, who have
# higher values of $x$.
#
# If we know how the two groups differ, we can repair the interval. Each calibration patient gets a weight $w(x)$: how much more often such a patient appears in the new hospital than in the old one. The threshold becomes a weighted quantile
# (eq. (39.6); Tibshirani et al. 2019):
#
# $$\hat q(x) = \text{the smallest } s \text{ with } \sum_{i:\,s_i \le s} w(x_i) \ \ge\ (1-\alpha)\Big(\sum_{i=1}^{n} w(x_i) + w(x)\Big)$$
#
# where $x$ is the new patient. With all weights equal to 1 this is eq. (39.2) again. In our example the density in the new hospital grows with $x^3$, so $w(x) = 4(x/3)^3$.

# %%
def weighted_threshold(scores, weights, new_weights, alpha=0.1):
    order = np.argsort(scores)
    total = np.cumsum(weights[order])
    position = np.searchsorted(total, (1 - alpha) * (total[-1] + new_weights))
    return np.append(scores[order], np.inf)[position]

weight = lambda x: 4 * (x / 3)**3
rows = []
for _ in range(300):
    x, y = new_patients(500)
    scores = np.abs(y - predict(x))
    x_sick = 3 * rng.beta(4, 1, 500)
    y_sick = 2 * np.sin(2 * x_sick) + x_sick + rng.normal(0, 0.2 + 0.4 * x_sick)
    x_same, y_same = new_patients(500)
    plain = prediction.conformal_threshold(scores)
    rows.append([np.mean(np.abs(y_same - predict(x_same)) <= plain), np.mean(np.abs(y_sick - predict(x_sick)) <= plain),
                 np.mean(np.abs(y_sick - predict(x_sick)) <= weighted_threshold(scores, weight(x), weight(x_sick)))])
rows = np.array(rows)
names = ["same hospital", "new hospital", "new hospital,\nweighted"]
for name, value in zip(names, rows.mean(axis=0)):
    print(f"{name.replace(chr(10), ' ')}: {value:.1%}")

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.boxplot(rows, widths=0.5, showfliers=False, medianprops={"color": plots.PALETTE["red"], "linewidth": 2})
ax.axhline(0.9, color="black", ls="--")
ax.set_xticks([1, 2, 3], names)
ax.set_ylabel("new patients inside")
course.show(fig, "new_hospital")

# %% [markdown]
# **What you see.** In the new hospital the promise is broken. The weights bring it back.
#
# This works only if the *relation* between $x$ and $y$ is the same in both hospitals, and if we know the weights. They can be estimated from many new patients without outcomes. If the relation itself has changed, only new calibration patients from the
# new hospital help.
#
# The same condition matters for groups. If one patient gives 500 cells, these cells are not 500 independent draws. Calibrate with whole patients (Modules 01 and 31).

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | a prediction for one patient is used for a decision | give an interval or a set, not only one value |
# | the noise differs between patients | quantile model plus calibration (CQR) |
# | a subgroup is important | report the coverage in this subgroup; calibrate it separately if it is large enough |
# | fewer than 20 calibration patients | do not promise 95% |
# | cells or samples from the same patients | split by patient |
# | new hospital, platform or batch | new calibration patients from there, or weights |
# | unknown cell types are possible | use a distance score next to the label set |
#
# In medicine this is still young. Vazquez and Facelli (2022) found only 14 papers with clinical uses, most of them made without practising doctors.

# %% [markdown]
# ## What to take away
#
# 1. Errors on patients that the model has not seen give an honest interval around any model.
# 2. Take the rank $(n+1)(1-\alpha)$, rounded up.
# 3. The promise is for the average patient, not for each group.
# 4. A quantile model makes the interval wide where it must be wide.
# 5. A set with several labels shows doubt between known types. It does not recognise unknown types.
# 6. A new population breaks the promise.
#
# ## Sources
#
# - Barber RF, Candes EJ, Ramdas A, Tibshirani RJ (2021). The limits of distribution-free conditional predictive inference. *Information and Inference* 10(2):455-482. [doi](https://doi.org/10.1093/imaiai/iaaa017)
# - Lei J, G'Sell M, Rinaldo A, Tibshirani RJ, Wasserman L (2018). Distribution-free predictive inference for regression. *Journal of the American Statistical Association* 113(523):1094-1111. [doi](https://doi.org/10.1080/01621459.2017.1307116)
# - Romano Y, Patterson E, Candes EJ (2019). Conformalized quantile regression. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1905.03222)
# - Tibshirani RJ, Barber RF, Candes EJ, Ramdas A (2019). Conformal prediction under covariate shift. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1904.06019)
# - Vazquez J, Facelli JC (2022). Conformal prediction in clinical medical sciences. *Journal of Healthcare Informatics Research* 6(3):241-252. [doi](https://doi.org/10.1007/s41666-021-00113-8)
#
# To read more: Angelopoulos AN, Bates S (2021). A gentle introduction to conformal prediction and distribution-free uncertainty quantification. [doi](https://doi.org/10.48550/arXiv.2107.07511)
#
# **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.ipynb).
