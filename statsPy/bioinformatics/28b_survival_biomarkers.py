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
# # Applied 28b: Survival and gene markers
#
# **Curriculum link:** Topic 28, equations (28.6)-(28.12)
# ([Topic 28](../../../docs/topics/topic-28-time-course-longitudinal-and-survival-data.md))
# **Core modules used:** 28a (survival), 08 (many tests), 31 (validation), 32 (causes).
#
# **Reading order:** step 55 of 74, about 75 minutes.
# **Next:** [Applied 54 Aging clocks and mortality scores](54_aging_clocks.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 28a we compared two groups with [Kaplan-Meier curves](../../../docs/terms/kaplan-meier-curve.md) and the Cox model. In Module 31 we saw how a prediction can flatter itself. Now we have thousands of genes and want to know: which ones tell us how long a patient will live?
#
# Two true stories show what can happen.
#
# - Paik et al. (2004) made a score from 21 genes for women with breast cancer. In 668 patients, the cancer came back within 10 years in 6.8% of the low-risk group and in 30.5% of the high-risk group.
# - Venet et al. (2011) tested gene lists that have nothing to do with cancer, for example one about laughing after a meal. They "predicted" survival too. Of the lists with more than 100 *random* genes, more than 90% did.
#
# How can both be true? We build such data and find out.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a Cox model for each gene, eqs. (28.9)-(28.10) | one function for all genes |
# | why random gene lists work | comparing with random lists, adjusting for growth |
# | why the "best" cut-point is a trap | trying many cuts |
# | the C-index | counting pairs of patients |
# | prognostic or predictive? | the [interaction](../../../docs/terms/interaction.md) with the treatment |
# | [immortal time](../../../docs/terms/selection-bias-and-immortal-time.md) | a landmark |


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
import lifelines                         # lifelines: survival analysis
from biostat import plots, survival, testing           # course library

course.setup("28b_survival_biomarkers")
rng = np.random.default_rng(28)

# %% [markdown]
# ## 1. The patients
#
# 300 patients, 1000 genes. Behind the scenes there is one hidden thing: how fast the tumour **grows**. It makes the risk of death higher: the [hazard](../../../docs/terms/hazard-and-hazard-ratio.md) is multiplied by 1.8 for each SD of growth. 400 of the 1000 genes follow the growth, some closely and some only a little. No gene has any own effect on survival.
#
# We watch each patient for 3 to 10 years. Who is still alive then is *[censored](../../../docs/terms/censoring.md)* (Module 28a).

# %%
patients, number = 300, 1000
growth = rng.normal(size=patients)
follows = np.concatenate([rng.uniform(0.2, 0.8, 400), np.zeros(600)])                   # correlation of each gene with the growth
genes = np.outer(growth, follows) + rng.normal(size=(patients, number)) * np.sqrt(1 - follows ** 2)

def live(log_hazard, rate=0.12, first=3, last=10):
    """Time to death or end of watching, and whether the death was seen."""
    death = rng.exponential(1 / (rate * np.exp(log_hazard)))
    end = rng.uniform(first, last, len(log_hazard))
    return np.minimum(death, end), death <= end

time, seen = live(np.log(1.8) * growth)
print(f"{seen.sum()} deaths among {patients} patients")

best = genes[:, np.argmax(follows)]                                                     # the gene closest to the growth
third = np.digitize(best, np.quantile(best, [1 / 3, 2 / 3]))
fig, ax = plt.subplots(figsize=(7.5, 4.6))
for g, (name, colour) in enumerate([("low", "blue"), ("middle", "grey"), ("high", "red")]):
    curve = survival.kaplan_meier(time[third == g], seen[third == g])
    ax.step(np.r_[0, curve["time"]], np.r_[1, curve["survival"]], where="post", lw=2, color=plots.PALETTE[colour], label=f"{name} expression")
    for t in range(0, 10, 2):
        ax.text(t, -0.25 - 0.07 * g, np.sum(time[third == g] >= t), ha="center", color=plots.PALETTE[colour], transform=ax.get_xaxis_transform())
ax.text(-0.3, -0.18, "still watched:", transform=ax.get_xaxis_transform())
ax.set(xlabel="years", ylabel="part alive", ylim=(0, 1.02))
ax.legend()
course.show(fig, "three_curves")

# %% [markdown]
# **What you see.** Patients with a high value of this gene die earlier. Under the plot stands how many patients are still watched. At the right end the curves rest on few people, so do not trust the last steps too much.

# %% [markdown]
# ## 2. A Cox model for each gene
#
# For one gene the model says (eq. (28.9)):
#
# $$h_i(t) = h_0(t)\, e^{\beta x_i}$$
#
# where $h_i(t)$ is the hazard of patient $i$, $h_0(t)$ the hazard of an average patient, $x_i$ the value of the gene in SD units, and $e^\beta$ the hazard ratio for one SD. We find $\beta$ as in Module 28a: at each death, compare the patient who died with all who were still at risk (eq. (28.10)). The next function does this for all genes at once.

# %%
# Saved in the course library as biostat/survival.py
def cox_each_gene(time, seen, X, rounds=6):
    """One Cox model per column of X (eqs. (28.9)-(28.10)); assumes no two deaths at the same time.

    Returns the log hazard ratio per unit, its standard error and the p-value of each column."""
    order = np.argsort(-np.asarray(time, float))                                        # longest time first: a running sum is then the risk set
    X, died = np.asarray(X, float)[order], np.asarray(seen, bool)[order]
    X = X - X.mean(axis=0)
    beta = np.zeros(X.shape[1])
    for _ in range(rounds):                                                             # Newton steps
        weight = np.exp(X * beta)
        total = np.cumsum(weight, axis=0)[died]
        mean = np.cumsum(weight * X, axis=0)[died] / total
        information = np.sum(np.cumsum(weight * X ** 2, axis=0)[died] / total - mean ** 2, axis=0)
        beta = beta + np.sum(X[died] - mean, axis=0) / information
    se = 1 / np.sqrt(information)
    return pd.DataFrame({"log_hr": beta, "se": se, "p": 2 * stats.norm.sf(np.abs(beta / se))})


# %%
z = stats.zscore(genes)
result = cox_each_gene(time, seen, z)
package = lifelines.CoxPHFitter().fit(pd.DataFrame({"time": time, "seen": seen, "gene": z[:, 0]}), "time", "seen")
print(f"gene 1: hazard ratio {np.exp(result.log_hr[0]):.3f}, lifelines {np.exp(package.params_['gene']):.3f}")

found = testing.bh_adjust(result.p.to_numpy()) < 0.05
print(f"found: {found[:400].sum()} of 400 genes that follow the growth, {found[400:].sum()} of the 600 others")

fig, ax = plt.subplots(figsize=(7, 4))
ax.scatter(np.exp(result.log_hr[400:]), -np.log10(result.p[400:]), s=10, color=plots.PALETTE["grey"], label="other genes")
ax.scatter(np.exp(result.log_hr[:400]), -np.log10(result.p[:400]), s=10, color=plots.PALETTE["red"], label="genes that follow the growth")
ax.set(xlabel="hazard ratio for one SD", ylabel="-log10 p")
ax.legend()
course.show(fig, "all_genes")

# %% [markdown]
# **What you see.** The function agrees with the package. About 7 of 10 genes that follow the growth are found, and only a few of the others.
#
# But remember how we made the data: no gene has an own effect. All these genes are only *signs* of one thing, the growth. The list looks like hundreds of discoveries. It is one.

# %% [markdown]
# ## 3. Random gene lists predict survival
#
# Now we do what Venet et al. did. We draw genes at random, average them to a score, and test the score. We do it 300 times for each list size.
#
# Then we repeat it after **adjusting** for growth: we measure the growth with 30 known growth genes, and subtract from each score the part that this measure explains (a regression, Module 9).

# %%
known = np.argsort(-follows)[:30]                                                       # genes known to follow the growth, as from a textbook
growth_score = stats.zscore(z[:, known].mean(axis=1))
others = np.setdiff1d(np.arange(number), known)

def random_lists(size, lists=300):
    scores = stats.zscore(np.column_stack([z[:, rng.choice(others, size, replace=False)].mean(axis=1) for _ in range(lists)]))
    adjusted = scores - np.outer(growth_score, growth_score @ scores / patients)
    return [np.mean(cox_each_gene(time, seen, s).p < 0.05) for s in (scores, adjusted)]

sizes = [1, 10, 50, 200]
random = pd.DataFrame([random_lists(size) for size in sizes], index=sizes, columns=["random list", "adjusted for growth"])
print(random.round(2).to_string())

fig, ax = plt.subplots(figsize=(7, 3.8))
for shift, column, colour in [(-0.2, "random list", "red"), (0.2, "adjusted for growth", "blue")]:
    ax.bar(np.arange(4) + shift, random[column], 0.38, color=plots.PALETTE[colour], label=column)
ax.axhline(0.05, color="black", ls="--")
ax.set_xticks(range(4), [f"{size} genes" if size > 1 else "1 gene" for size in sizes])
ax.set_ylabel("lists with p < 0.05")
ax.legend(loc="upper left")
course.show(fig, "random_lists")

# %% [markdown]
# **What you see.** A single random gene is linked to survival in about 1 of 3 cases. With 50 random genes the score works *always*. After adjusting for growth only the usual 5% are left.
#
# **Why.** One gene follows the growth only a little, with much noise. In an average of 50 genes the noise cancels, but the growth stays, because many genes share it. So nearly every long list measures the growth.
#
# In the study of Venet et al. more than half of the genes in breast cancer were linked to a growth marker, and 28 of 47 published gene lists were not better than random lists of the same size. So "our list predicts survival" says nothing about the biology of the list. Ask two more questions: is it better than random lists of the same
# size? Does it add something to what we already know, such as growth, stage and age?

# %% [markdown]
# ## 4. The "best" cut-point
#
# Doctors like two groups: high and low. But where to cut? Many papers try all cuts and take the one with the smallest [p-value](../../../docs/terms/p-value.md). We do this with 1000 markers that are pure noise.

# %%
noise = rng.normal(size=(patients, 1000))
cuts = np.arange(0.2, 0.81, 0.05)
p_cut = np.array([cox_each_gene(time, seen, noise > np.quantile(noise, cut, axis=0)).p for cut in cuts])
print(f"false alarms: cut fixed at the median {np.mean(p_cut[6] < 0.05):.2f}, best of {len(cuts)} cuts {np.mean(p_cut.min(axis=0) < 0.05):.2f}")

def one_marker_study():
    marker = rng.normal(size=patients)
    time, seen = live(np.log(1.25) * marker)
    return cox_each_gene(time, seen, np.column_stack([marker, marker > np.median(marker)])).p < 0.05

power = np.mean([one_marker_study() for _ in range(500)], axis=0)
print(f"a real marker (hazard ratio 1.25) is found: as a number {power[0]:.2f}, cut at the median {power[1]:.2f}")

fig, ax = plt.subplots(figsize=(7.5, 3.6))
ax.hist(p_cut.min(axis=0), np.linspace(0, 1, 21), color=plots.PALETTE["red"], label="best cut")
ax.hist(p_cut[6], np.linspace(0, 1, 21), histtype="step", lw=2.5, color=plots.PALETTE["blue"], label="cut at the median")
ax.set(xlabel="p-value of a marker that is pure noise", ylabel="markers")
ax.legend()
course.show(fig, "best_cut")

# %% [markdown]
# **What you see.** With one fixed cut the false alarms are at 5%, as they should be. With the best of 13 cuts they are at about 25%.
#
# And cutting costs [power](../../../docs/terms/power.md), even if done honestly. A real marker is found in about 3 of 4 studies as a number, but only in 58% after cutting it at the median. The cut throws away who is far from the middle and who is close to it.
#
# Royston et al. (2006) say the same in the title of their paper: cutting is "a bad idea". Keep the marker as a number. If a doctor needs a cut, choose it before, and test it in new patients.

# %% [markdown]
# ## 5. How good is a risk score?
#
# The **C-index** is the [AUC](../../../docs/terms/auc.md) (Module 31) for survival. Take two patients. Did the one with the higher score die first? The C-index is the part of all usable pairs where this is true:
#
# $$C = \frac{\#\{(i,j): T_i < T_j,\ i \text{ died},\ s_i > s_j\}}{\#\{(i,j): T_i < T_j,\ i \text{ died}\}}$$
#
# where $T_i$ is the time and $s_i$ the score of patient $i$. A coin gives 0.5, a perfect order gives 1.

# %%
# Saved in the course library as biostat/survival.py
def c_index(time, seen, score):
    """Part of the usable pairs in which the patient with the higher score died first (ties count one half)."""
    time, seen, score = np.asarray(time, float), np.asarray(seen, bool), np.asarray(score, float)
    usable = (time[:, None] < time[None, :]) & seen[:, None]
    better = (score[:, None] > score[None, :]) + 0.5 * (score[:, None] == score[None, :])
    return np.sum(usable * better) / np.sum(usable)


# %% [markdown]
# ### Example 1: The C-index by hand
#
# **Goal.** Four patients: A died after 2 years (score 0.9), B died after 4 years (score 0.3), C was alive at 5 years and then lost (score 0.6), D died after 7 years (score 0.1). Compute the C-index.

# %%
print("C-index:", c_index([2, 4, 5, 7], [True, True, False, True], [0.9, 0.3, 0.6, 0.1]))

# %% [markdown]
# **What you see.** 0.8.
#
# **Why.** Usable pairs are A-B, A-C, A-D, B-C and B-D. The pair C-D is not usable: we do not know if C died before D. Only B-C is in the wrong order: C lived longer but had the higher score. So 4 of 5.
#
# Now we build a score: take the 50 genes with the smallest p-values, and add them up with their log hazard ratios as weights. We use 200 patients to build and 100 to test, and repeat this 40 times. We also do the same with 1000 genes that are pure noise.

# %%
def build(X, choose, fit):
    """Score of all patients: the genes are chosen with the patients `choose`, the weights come from `fit`."""
    top = np.argsort(cox_each_gene(time[choose], seen[choose], X[choose]).p.to_numpy())[:50]
    return X[:, top] @ cox_each_gene(time[fit], seen[fit], X[fit][:, top]).log_hr.to_numpy()

def one_split():
    order = rng.permutation(patients)
    old, new, everyone = order[:200], order[200:], np.arange(patients)
    row = {}
    for name, X in [("real genes", z), ("noise", rng.normal(size=(patients, number)))]:
        honest, leak = build(X, old, old), build(X, everyone, old)
        row[name] = [c_index(time[old], seen[old], honest[old]), c_index(time[new], seen[new], leak[new]), c_index(time[new], seen[new], honest[new])]
    row["growth score alone"] = [c_index(time[old], seen[old], growth_score[old]), np.nan, c_index(time[new], seen[new], growth_score[new])]
    return pd.DataFrame(row, index=["the same patients", "new patients, but they helped to choose genes", "new patients"])

splits = sum(one_split() for _ in range(40)) / 40
course.show_table(splits, digits=2)

# %% [markdown]
# **What you see.** The noise shows the size of the lie. In the same patients the score looks excellent, although there is nothing to find. New patients who helped to choose the genes still give a good value. Only truly new patients tell the truth: 0.5, a coin.
#
# The real genes keep a value of about 0.66 in new patients. But look at the last column: the simple growth score does the same. Our 50 genes added nothing.
#
# Michiels et al. (2005) repeated seven large published studies with many random splits. The chosen genes changed strongly from split to split, and in five of the seven studies the prediction was not better than chance.
#
# **Limits of the C-index.** It only looks at the order, not at the size of the risk. It also depends on how long people were watched; Uno et al. (2011) give a version without this problem. For a question like "what is the risk of death within 10 years?" it can even prefer the wrong model, and the AUC at 10 years is better (Blanche et al. 2019).

# %% [markdown]
# ## 6. Prognostic or predictive?
#
# These two words sound alike, but they answer different questions:
#
# - A **prognostic** marker tells how the disease will go, with any treatment.
# - A **predictive** marker tells who has a benefit from *this* treatment.
#
# We simulate a [randomised](../../../docs/terms/randomisation.md) trial with 2000 patients. With marker A the risk is doubled, with and without the drug, and the drug helps all of them the same. Marker B does nothing alone, but the drug works only in patients who have it.

# %%
size = 2000
drug, marker_a, marker_b = rng.integers(0, 2, (3, size)).astype(bool)
trials = {"marker A": (marker_a, np.log(2) * marker_a + np.log(0.6) * drug), "marker B": (marker_b, np.log(0.4) * (drug & marker_b))}

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
rows = {}
for ax, (name, (marker, log_hazard)) in zip(axes, trials.items()):
    years, died = live(log_hazard, rate=0.15)
    parts = [cox_each_gene(years[marker == m], died[marker == m], drug[marker == m][:, None]).iloc[0] for m in (False, True)]
    change = (parts[1].log_hr - parts[0].log_hr) / np.hypot(parts[0].se, parts[1].se)
    without = cox_each_gene(years[~drug], died[~drug], marker[~drug][:, None]).iloc[0]
    rows[name] = {"marker, without drug": np.exp(without.log_hr), "drug, marker absent": np.exp(parts[0].log_hr), "drug, marker present": np.exp(parts[1].log_hr), "p of the interaction": 2 * stats.norm.sf(abs(change))}
    for m, colour in [(False, "blue"), (True, "red")]:
        for d, line in [(False, "--"), (True, "-")]:
            curve = survival.kaplan_meier(years[(marker == m) & (drug == d)], died[(marker == m) & (drug == d)])
            ax.step(np.r_[0, curve["time"]], np.r_[1, curve["survival"]], where="post", ls=line, lw=2, color=plots.PALETTE[colour], label=f"marker {'present' if m else 'absent'}, {'drug' if d else 'no drug'}")
    ax.set(title=name, xlabel="years", ylim=(0, 1.02))
axes[0].set_ylabel("part alive")
axes[0].legend(fontsize=9)
course.show(fig, "two_kinds_of_marker")
course.show_table(pd.DataFrame(rows).T, digits=3)

# %% [markdown]
# **What you see.** The first three columns are hazard ratios. Marker A: patients with the marker die earlier, but the distance between "drug" and "no drug" is similar for both. It is prognostic. Marker B: without the drug it makes no real difference, but only patients with it gain from the drug. It is predictive.
#
# So a marker with a strong link to survival may be useless for choosing a drug. Ballman (2015) gives the rule: to show that a marker is predictive you need patients with and without the drug, best randomised, and a test of the **interaction**. The 21-gene score from the beginning was tested in this way later: Sparano et al. (2018) randomised 6711
# women with a middle score. Without chemotherapy they did about as well as with it, except for some women of 50 years or younger.

# %% [markdown]
# ## 7. Immortal time
#
# "Patients whose tumour became smaller lived longer. So the drug works!" This sounds good, but it is a trap. To be a *responder* you must live long enough to respond. The time until the response is called **immortal**: a responder cannot have died in it.
#
# We simulate patients where the response has *no* effect on survival, and compare in two ways. (1) From the start. (2) From a **landmark**: choose one time, here 1 year. Take only patients who are alive then, sort them by what happened *before* it, and count time from there.

# %%
def response_study(n=400):
    death, response = rng.exponential(5, n), rng.exponential(2, n)
    time, seen = np.minimum(death, 10), death <= 10
    return time, seen, response < time, response < 1

def both_ways(time, seen, ever, early):
    alive = time > 1
    start = cox_each_gene(time, seen, ever[:, None]).iloc[0]
    landmark = cox_each_gene(time[alive] - 1, seen[alive], early[alive][:, None]).iloc[0]
    return [np.exp(start.log_hr), start.p < 0.05, np.exp(landmark.log_hr), landmark.p < 0.05]

many = np.mean([both_ways(*response_study()) for _ in range(300)], axis=0)
print(f"from the start:    average hazard ratio {many[0]:.2f}, false alarms {many[1]:.2f}")
print(f"from the landmark: average hazard ratio {many[2]:.2f}, false alarms {many[3]:.2f}")

years, died, ever, early = response_study()
alive = years > 1
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
for ax, y, d, group, title in [(axes[0], years, died, ever, "from the start"), (axes[1], years[alive] - 1, died[alive], early[alive], "from the landmark at 1 year")]:
    for g, name, colour in [(True, "responders", "green"), (False, "non-responders", "grey")]:
        curve = survival.kaplan_meier(y[group == g], d[group == g])
        ax.step(np.r_[0, curve["time"]], np.r_[1, curve["survival"]], where="post", lw=2, color=plots.PALETTE[colour], label=name)
    ax.set(title=title, xlabel="years", ylim=(0, 1.02))
axes[0].set_ylabel("part alive")
axes[0].legend()
course.show(fig, "immortal_time")

# %% [markdown]
# **What you see.** Counted from the start, responders seem to have a much lower risk, in every study. Nothing of it is true. From the landmark the hazard ratio is 1 and the false alarms are near 5%.
#
# This error is old and still common. Anderson et al. (1983) described it for the response of tumours. Suissa (2008) found it in studies of medicines: the longer the immortal time, the larger the false benefit. Dafni (2011) explains the landmark method and its limits: the result is only about patients who reached the landmark.

# %% [markdown]
# ## 8. What to do when
#
# | Situation | Do this |
# |---|---|
# | many genes, one survival time | one Cox model per gene, adjusted p-values |
# | a gene list "predicts survival" | compare with random lists; adjust for growth, stage and age |
# | somebody wants two groups | keep the number; or fix the cut before you look |
# | a risk score | C-index in new patients; the choice of genes must not see them |
# | "who should get the drug?" | a randomised comparison and the interaction |
# | groups defined by something that happens later | a landmark, or a marker that changes with time in the Cox model |
# | writing the paper | follow REMARK, the guideline for tumour markers (McShane et al. 2005) |

# %% [markdown]
# ## What to take away
#
# 1. Hundreds of genes can be signs of one hidden thing.
# 2. In such data random lists predict survival too. Compare with them.
# 3. The best of many cuts is a false friend.
# 4. Prognostic is not predictive.
# 5. Never sort patients by the future.
#
# ## Sources
#
# - Anderson JR, Cain KC, Gelber RD (1983). Analysis of survival by tumor response. *Journal of Clinical Oncology* 1(11):710-719. [doi](https://doi.org/10.1200/JCO.1983.1.11.710)
# - Ballman KV (2015). Biomarker: predictive or prognostic? *Journal of Clinical Oncology* 33(33):3968-3971. [doi](https://doi.org/10.1200/JCO.2015.63.3651)
# - Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year predicted risks. *Biostatistics* 20(2):347-357. [doi](https://doi.org/10.1093/biostatistics/kxy006)
# - Dafni U (2011). Landmark analysis at the 25-year landmark point. *Circulation: Cardiovascular Quality and Outcomes* 4(3):363-371. [doi](https://doi.org/10.1161/CIRCOUTCOMES.110.957951)
# - McShane LM, et al. (2005). REporting recommendations for tumour MARKer prognostic studies (REMARK). *British Journal of Cancer* 93(4):387-391. [doi](https://doi.org/10.1038/sj.bjc.6602678)
# - Michiels S, Koscielny S, Hill C (2005). Prediction of cancer outcome with microarrays: a multiple random validation strategy. *Lancet* 365(9458):488-492. [doi](https://doi.org/10.1016/S0140-6736(05)17866-0)
# - Paik S, et al. (2004). A multigene assay to predict recurrence of tamoxifen-treated, node-negative breast cancer. *New England Journal of Medicine* 351(27):2817-2826. [doi](https://doi.org/10.1056/NEJMoa041588)
# - Royston P, Altman DG, Sauerbrei W (2006). Dichotomizing continuous predictors in multiple regression: a bad idea. *Statistics in Medicine* 25(1):127-141. [doi](https://doi.org/10.1002/sim.2331)
# - Sparano JA, et al. (2018). Adjuvant chemotherapy guided by a 21-gene expression assay in breast cancer. *New England Journal of Medicine* 379(2):111-121. [doi](https://doi.org/10.1056/NEJMoa1804710)
# - Suissa S (2008). Immortal time bias in pharmaco-epidemiology. *American Journal of Epidemiology* 167(4):492-499. [doi](https://doi.org/10.1093/aje/kwm324)
# - Uno H, et al. (2011). On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. *Statistics in Medicine* 30(10):1105-1117. [doi](https://doi.org/10.1002/sim.4154)
# - Venet D, Dumont JE, Detours V (2011). Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Computational Biology* 7(10):e1002240. [doi](https://doi.org/10.1371/journal.pcbi.1002240)
#
# **Next:** [Applied 54 Aging clocks and mortality scores](54_aging_clocks.ipynb).
