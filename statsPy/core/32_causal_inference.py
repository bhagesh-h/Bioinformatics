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
# # Module 32: Causal inference for observational bioinformatics
#
# **Curriculum link:** Topic 32, equations (32.1)-(32.8)
# ([Topic 32](../../../docs/topics/topic-32-causal-inference-for-observational-bioinformatics.md))
# **Assumes:** `01`, `11`, `13`.
# **Reading order:** step 37 of 72, about 90 minutes.
#
# **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 01 gave every patient two potential outcomes: one with the
# treatment and one without. We see only one of them. When a coin decides who is treated,
# the groups are alike and their difference is the effect. Module 31 was
# about prediction. There it does not matter *why* a gene predicts the disease.
#
# Now it matters. **If we give this drug, will patients do better?** And nobody
# threw a coin: doctors chose who gets the drug. A common reaction is to put every
# variable we have into the regression, "to be safe". This module shows that some
# variables repair the answer and others destroy it. The data cannot tell
# you which is which. You need to think about causes first.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [confounder](../../../docs/terms/confounder.md), [mediator](../../../docs/terms/mediator.md), [collider](../../../docs/terms/collider.md) | the same regression with and without a third variable |
# | choosing samples can create a [correlation](../../../docs/terms/correlation.md) | selecting rows with True and False |
# | the average treatment effect by standardisation, eqs. (32.1)-(32.2a) | `groupby` and a weighted mean |
# | the [propensity score](../../../docs/terms/propensity-score.md) and weighting, eqs. (32.3)-(32.4) | [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) |
# | two chances to be right: AIPW, eq. (32.5) | a simulation |
# | overlap and balance | standardised differences |
# | direct and indirect effects, eqs. (32.6)-(32.7) | |
# | how strong must a hidden cause be? the [E-value](../../../docs/terms/e-value-sensitivity-analysis.md), eq. (32.8) | |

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
import statsmodels.api as sm             # statsmodels: linear and logistic regression
import statsmodels.formula.api as smf    # statsmodels: regression from a formula
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("32_causal_inference")
rng = np.random.default_rng(32)

# %% [markdown]
# ## 1. One regression, three stories
#
# A drug $A$ may change the blood pressure $Y$. There is a third variable. Should it go into the
# regression? That depends on where it stands. We draw an arrow from each cause to its
# effect. Such a drawing is a **causal diagram** (Greenland et al. 1999).
#
# - **Confounder** $Z$, for example age. Older patients get the drug more often, and age
#   raises blood pressure. $Z$ causes both.
# - **Mediator** $M$, for example body weight. The drug lowers weight, and weight acts on blood
#   pressure. $M$ is a part of *how* the drug works.
# - **Collider** $C$, for example a visit to the clinic. People on the drug come for control visits, and people
#   with high blood pressure come because of it. $C$ is an effect of both.

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
plots.causal_diagram(axes[0], {"A": (0, 0), "Y": (2, 0), "Z": (1, 1)}, [("Z", "A"), ("Z", "Y"), ("A", "Y")], highlight="Z", title="confounder: Z causes both")
plots.causal_diagram(axes[1], {"A": (0, 0), "Y": (2, 0), "M": (1, 1)}, [("A", "M"), ("M", "Y"), ("A", "Y")], highlight="M", title="mediator: M lies on the way")
plots.causal_diagram(axes[2], {"A": (0, 0), "Y": (2, 0), "C": (1, 1)}, [("A", "C"), ("Y", "C"), ("A", "Y")], highlight="C", title="collider: C is an effect of both")
course.show(fig, "three_diagrams")

# %% [markdown]
# We simulate 5,000 patients for each drawing. In all three, $A$ changes $Y$ directly by 1. In the second drawing another 1 goes
# through $M$, so there the total effect is 2. We run the regression twice, without and with
# the third variable.

# %%
n = 5000

def effect_of_a(data, formula):
    return smf.ols(formula, data).fit().params["A"]

def noise():
    return rng.normal(size=n)

confounder = pd.DataFrame({"third": noise()})
confounder["A"] = confounder["third"] + noise()
confounder["Y"] = 1 * confounder["A"] + 2 * confounder["third"] + noise()

mediator = pd.DataFrame({"A": noise()})
mediator["third"] = mediator["A"] + noise()
mediator["Y"] = 1 * mediator["A"] + 1 * mediator["third"] + noise()

collider = pd.DataFrame({"A": noise()})
collider["Y"] = 1 * collider["A"] + noise()
collider["third"] = collider["A"] + collider["Y"] + noise()

rows = {}
for name, data, truth in [("confounder", confounder, 1), ("mediator", mediator, 2), ("collider", collider, 1)]:
    rows[name] = {"true total effect": truth, "without the third variable": effect_of_a(data, "Y ~ A"), "with it": effect_of_a(data, "Y ~ A + third")}
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.**
#
# - **Confounder.** Without it, the effect is doubled. With it, the answer is right.
# - **Mediator.** Without it, we get the total effect. With it, we get only the direct part. That is the answer to
#   another question. Schisterman et al. (2009) call this *overadjustment*.
# - **Collider.** Without it, the answer is right. With it, the effect is gone.
#
# The computer runs the same command each time. Nothing in the output warns you. Only the drawing says which
# column is right.
#
# One more trap. In the first regression the coefficient of $Z$ is *not* "the effect of age". It is only the part of the
# effect of age that does not go through the drug. Westreich and Greenland (2013) call
# it the "table 2 fallacy" to read every row of a regression table as an effect.

# %% [markdown]
# ## 2. Choosing samples is adjusting too
#
# You can fall into the collider trap without any regression. A biopsy is sequenced
# if the disease is severe (doctors want to know) or if the RNA is good (it works). In all
# patients, severity and RNA quality have nothing to do with each other.

# %%
severity = rng.normal(size=2000)
rna_quality = rng.normal(size=2000)
sequenced = severity + rna_quality + rng.normal(0, 0.5, 2000) > 1.2

fig, ax = plt.subplots(figsize=(6, 4.6))
ax.scatter(severity[~sequenced], rna_quality[~sequenced], s=8, color="grey", alpha=0.35, label="not sequenced")
ax.scatter(severity[sequenced], rna_quality[sequenced], s=10, color=plots.PALETTE["red"], label="sequenced")
ax.set_xlabel("severity of the disease")
ax.set_ylabel("RNA quality")
ax.set_title(f"correlation: all {np.corrcoef(severity, rna_quality)[0, 1]:.2f}, sequenced only {np.corrcoef(severity[sequenced], rna_quality[sequenced])[0, 1]:.2f}")
ax.legend(loc="lower left")
course.show(fig, "selection")

# %% [markdown]
# **What you see.** In the red points, severe disease goes with bad RNA. In all points there is
# no relation.
#
# **Why.** If a sequenced sample has bad RNA, there must be another reason why it was chosen: it is
# severe.
#
# Griffith et al. (2020) discuss this for COVID-19. Many studies used people who were tested or in hospital. In UK
# Biobank the tested people differed from the others in a range of traits. Risk
# factors found in such a group can be produced by the selection.

# %% [markdown]
# ### Example 1: Does smoking protect small babies?
#
# **Goal.** Among babies with a low birth weight, those of smoking mothers die *less* often than the others. In the US
# in 1991 the ratio was 0.79, although smoking raises mortality overall (Hernandez-Diaz et al. 2006). Can this
# happen if smoking never helps? We simulate a million births. Smoking and birth defects both cause a low
# weight. Both raise the risk of death.

# %%
n_births = 1_000_000
smokes = rng.random(n_births) < 0.2
defect = rng.random(n_births) < 0.02                                       # not caused by smoking
low_weight = rng.random(n_births) < 0.04 + 0.08 * smokes + 0.50 * defect
dies = rng.random(n_births) < 0.004 + 0.002 * smokes + 0.10 * defect       # smoking always adds risk

babies = pd.DataFrame({"smokes": smokes, "defect": defect, "low_weight": low_weight, "dies": dies})
rows = {}
for name, group in [("all babies", babies), ("low birth weight only", babies[babies["low_weight"]])]:
    risk = group.groupby("smokes")["dies"].mean()
    share = group.groupby("smokes")["defect"].mean()
    rows[name] = {"deaths per 1,000, no smoking": 1000 * risk[False], "smoking": 1000 * risk[True], "risk ratio": risk[True] / risk[False],
                  "with a defect, no smoking": share[False], "with a defect, smoking": share[True]}
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** Over all babies smoking raises the risk. Among small babies it seems to protect. The last two columns show
# why: small babies of non-smokers have a defect much more often.
#
# **Why.** Birth weight is a collider of smoking and defects. A small baby of a non-smoker must be small for
# another reason, and that reason is often worse. The authors show with causal diagrams that this alone can
# produce the "paradox". Our numbers are invented, so they show the mechanism, not its size.

# %% [markdown]
# ## 3. The effect we want, and how to get it by standardisation
#
# Suppose the drawing has only confounders. The target is the **average treatment effect** (eq. (32.1)):
#
# $$\mathrm{ATE} = \mathbb E[Y(1) - Y(0)]$$
#
# where $Y(1)$ and $Y(0)$ are the outcomes of the same patient with and without the drug. The simplest way to
# get it: compare treated and untreated patients *of the same kind*, and then average over
# all kinds of patients (eqs. (32.2)-(32.2a)):
#
# $$\mathbb E[Y(a)] = \sum_z \mathbb E[Y \mid A = a, Z = z]\,\Pr(Z = z)$$
#
# where $z$ runs over the kinds of patients, for example young and old. This is **standardisation**. Here it is
# by hand. 1,000 patients, 600 young and 400 old. The outcome is a symptom score, so lower is better.

# %%
table = pd.DataFrame({"patients": [500, 100, 100, 300], "mean score": [4.0, 3.0, 8.0, 7.0]},
                     index=pd.MultiIndex.from_product([["young", "old"], ["no drug", "drug"]], names=["age", "group"]))
print(table)

scores = table["mean score"].unstack("group")
patients = table["patients"].unstack("group")
naive = (scores * patients).sum() / patients.sum()                         # each group with its own mix of ages
share_of_age = patients.sum(axis=1) / patients.sum().sum()                 # the mix of ages of all patients
standardised = scores.mul(share_of_age, axis=0).sum()
print(f"\nnaive:         drug {naive['drug']:.2f}, no drug {naive['no drug']:.2f}, difference {naive['drug'] - naive['no drug']:+.2f}")
print(f"standardised:  drug {standardised['drug']:.2f}, no drug {standardised['no drug']:.2f}, difference {standardised['drug'] - standardised['no drug']:+.2f}")

# %% [markdown]
# **What you see.** The drug lowers the score by 1 in the young and by 1 in the old. The naive comparison
# says that it makes patients *worse*, because three quarters of the treated are old. With the same mix of ages in
# both groups the effect is -1, as it should be.

# %% [markdown]
# ## 4. The other way: weights from the propensity score
#
# With ten confounders there are too many kinds of patients for a table. The **propensity score** puts them
# into one number: the chance that this patient gets the drug (eq. (32.3)):
#
# $$e(\mathbf Z) = \Pr(A = 1 \mid \mathbf Z)$$
#
# Imagine five similar patients with $e = 0.2$. One of them gets the drug. This one has to stand for all
# five, so it gets the weight 5. In general (eq. (32.4)):
#
# $$w_i = \frac{A_i}{\hat e_i} + \frac{1 - A_i}{1 - \hat e_i}$$
#
# Then we take the weighted mean of each group and subtract. (We divide by the
# sum of the weights in each group, so the weights of a group always add up to 1. Some books divide by the number of
# patients instead. In large samples the two are nearly the same.)

# %% [markdown]
# ### Example 2: Weights by hand
#
# **Goal.** Six patients with known propensity. Find the weights and the effect.

# %%
six = pd.DataFrame({"A": [1, 1, 1, 0, 0, 0], "propensity": [0.2, 0.5, 0.8, 0.2, 0.5, 0.8], "Y": [5, 4, 6, 1, 2, 3]})
six["weight"] = np.where(six["A"] == 1, 1 / six["propensity"], 1 / (1 - six["propensity"]))
print(six.to_string(index=False))
means = six.groupby("A")[["Y", "weight"]].apply(lambda group: np.average(group["Y"], weights=group["weight"]))
print(f"weighted means: drug {means[1]:.2f}, no drug {means[0]:.2f}, effect {means[1] - means[0]:.2f}")

# %% [markdown]
# **What you see.** The treated patient with propensity 0.2 and the untreated one with 0.8 count five times.
#
# **Why.** They are the surprising ones. They tell us about patients who usually get the other choice.
#
# A third way uses both ideas. **AIPW** starts from a regression model for the outcome and repairs it
# with the weighted [residuals](../../../docs/terms/residual.md) (eq. (32.5)):
#
# $$\frac 1n\sum_i\left[\hat m_1(\mathbf Z_i) - \hat m_0(\mathbf Z_i) + \frac{A_i(Y_i - \hat m_1(\mathbf Z_i))}{\hat e_i} - \frac{(1 - A_i)(Y_i - \hat m_0(\mathbf Z_i))}{1 - \hat e_i}\right]$$
#
# where $\hat m_1(\mathbf Z_i)$ and $\hat m_0(\mathbf Z_i)$ are the predicted outcomes of patient $i$ with and without the drug.

# %%
# Saved in the course library as biostat/causal.py
import numpy as np
import statsmodels.api as sm


def propensity_scores(A, Z):
    """Chance of being treated, from a logistic regression on the confounders Z (one column each)."""
    X = sm.add_constant(np.asarray(Z, float))
    return np.asarray(sm.GLM(np.asarray(A), X, family=sm.families.Binomial()).fit().predict(X))


def treatment_weights(A, propensity):
    """One over the chance of the treatment that the patient really got."""
    return np.where(np.asarray(A) == 1, 1 / propensity, 1 / (1 - propensity))


def average_effects(Y, A, Z_outcome, Z_propensity):
    """The average treatment effect in four ways. The two models may use different confounder columns."""
    Y, A = np.asarray(Y, float), np.asarray(A)
    propensity = propensity_scores(A, Z_propensity)
    w = treatment_weights(A, propensity)
    X = sm.add_constant(np.asarray(Z_outcome, float))
    m1 = X @ np.linalg.lstsq(X[A == 1], Y[A == 1], rcond=None)[0]         # predicted outcome of everybody with the drug
    m0 = X @ np.linalg.lstsq(X[A == 0], Y[A == 0], rcond=None)[0]         # and without
    return {"naive difference": Y[A == 1].mean() - Y[A == 0].mean(),
            "standardisation": np.mean(m1 - m0),
            "weighting": np.average(Y[A == 1], weights=w[A == 1]) - np.average(Y[A == 0], weights=w[A == 0]),
            "AIPW": np.mean(m1 - m0 + A * (Y - m1) / propensity - (1 - A) * (Y - m0) / (1 - propensity))}


# %% [markdown]
# Now 2,000 patients. Older patients and smokers get the drug more often, and they also have
# higher scores. The drug itself adds 2 to every score.

# %%
from biostat import causal

n = 2000
patients = pd.DataFrame({"age": rng.normal(50, 10, n), "smoker": (rng.random(n) < 0.3).astype(int)})
chance = 1 / (1 + np.exp(-(-0.5 + 0.08 * (patients["age"] - 50) + 1.0 * patients["smoker"])))
patients["A"] = (rng.random(n) < chance).astype(int)
patients["Y"] = 2 * patients["A"] + 0.1 * (patients["age"] - 50) + 1.5 * patients["smoker"] + rng.normal(size=n)

Z = patients[["age", "smoker"]]
effects = causal.average_effects(patients["Y"], patients["A"], Z, Z)
course.show_table(pd.DataFrame({"estimate": effects, "truth": 2.0}), digits=2)

# %% [markdown]
# **What you see.** The naive difference is far too large. The three adjusted estimates are
# all close to 2.

# %% [markdown]
# ## 5. What if a model is wrong?
#
# Standardisation needs a good model for the *outcome*. Weighting needs a good model for the
# *treatment*. Real models are never perfect. What happens if we get the shape of an effect wrong?
#
# Let the middle-aged be the healthiest: both the outcome and the choice of drug depend on age in a curve. A
# "right" model gets age and age squared. A "wrong" model gets a straight line only. We repeat the
# study 300 times. The truth is again 2.

# %%
scenarios = {"both models right": (True, True), "outcome model wrong": (False, True), "treatment model wrong": (True, False), "both wrong": (False, False)}
methods = ["standardisation", "weighting", "AIPW"]
found = {name: [] for name in scenarios}
for study in range(300):
    age = rng.normal(size=1000)                                            # in standard deviations from the mean
    A = (rng.random(1000) < 1 / (1 + np.exp(-(-0.5 + 0.5 * age + 0.4 * age**2)))).astype(int)
    Y = 2 * A + age + age**2 + rng.normal(size=1000)
    right, wrong = np.column_stack([age, age**2]), age[:, None]
    for name, (outcome_right, treatment_right) in scenarios.items():
        result = causal.average_effects(Y, A, right if outcome_right else wrong, right if treatment_right else wrong)
        found[name].append([result[method] for method in methods])
course.show_table(pd.DataFrame({name: np.mean(values, axis=0) for name, values in found.items()}, index=methods).T, digits=2)

fig, axes = plt.subplots(1, 4, figsize=(15, 3.8), sharey=True)
for ax, (name, values) in zip(axes, found.items()):
    ax.boxplot(np.array(values), widths=0.6, showfliers=False, medianprops={"color": plots.PALETTE["red"], "linewidth": 2})
    ax.axhline(2, color="black", ls="--")
    ax.set_xticks([1, 2, 3], methods)
    ax.set_title(name)
axes[0].set_ylim(1.4, 3.3)
axes[0].set_ylabel("estimated effect (truth: 2)")
course.show(fig, "wrong_models")

# %% [markdown]
# **What you see.** Standardisation fails when the outcome model is wrong. Weighting fails when the treatment
# model is wrong. AIPW survives either error. This is called **doubly robust** (Funk et al. 2011). But look at the last panel: with
# both models wrong it fails too. Two chances are not a guarantee.

# %% [markdown]
# ## 6. Two checks: overlap and balance
#
# **Overlap.** Weighting compares similar patients. If all patients above 80 get the drug, no untreated
# patient above 80 can be compared with them. Then some propensities are close to 0 or 1 and some weights are
# huge.
#
# **Balance.** After weighting, the two groups should have the same mix of ages and smokers. We measure
# the **standardised mean difference**:
#
# $$\mathrm{SMD} = \frac{\bar z_1 - \bar z_0}{\sqrt{(s_1^2 + s_0^2)/2}}$$
#
# where $\bar z_1$ and $\bar z_0$ are the (weighted) means of a confounder in the two groups, and $s_1^2$ and $s_0^2$ are their
# [variances](../../../docs/terms/variance.md). There is no agreed limit. Some authors call a difference
# below 0.1 negligible (reviewed by Austin and Stuart 2015), and we use that here. Do not use [p-values](../../../docs/terms/p-value.md) here:
# in a large study every tiny difference is significant.

# %%
# Saved in the course library as biostat/causal.py
def standardised_difference(z, A, weights=None):
    """Difference of the two group means of a confounder, in standard deviations."""
    z, A = np.asarray(z, float), np.asarray(A)
    weights = np.ones(len(z)) if weights is None else np.asarray(weights)
    mean = [np.average(z[A == a], weights=weights[A == a]) for a in (0, 1)]
    variance = [np.average((z[A == a] - mean[a]) ** 2, weights=weights[A == a]) for a in (0, 1)]
    return (mean[1] - mean[0]) / np.sqrt((variance[0] + variance[1]) / 2)


# %%
from biostat import causal

propensity = causal.propensity_scores(patients["A"], Z)
w = causal.treatment_weights(patients["A"], propensity)
balance = pd.DataFrame({"before": [causal.standardised_difference(Z[name], patients["A"]) for name in Z],
                        "after weighting": [causal.standardised_difference(Z[name], patients["A"], w) for name in Z]}, index=Z.columns)
course.show_table(balance, digits=2)
print(f"largest weight {w.max():.1f}")

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
bins = np.linspace(0, 1, 31)
treated = patients["A"].to_numpy() == 1
axes[0].hist(propensity[treated], bins, color=plots.PALETTE["red"], label="got the drug")
axes[0].hist(propensity[~treated], bins, weights=-np.ones(np.sum(~treated)), color=plots.PALETTE["blue"], label="did not (drawn downwards)")
axes[0].axhline(0, color="black", lw=0.8)
axes[0].set_xlabel("propensity score")
axes[0].set_ylabel("patients")
axes[0].set_title("Overlap")
axes[0].legend(fontsize=9)
for row, name in enumerate(balance.index):
    axes[1].plot(balance.loc[name], [row, row], color="grey")
    axes[1].plot(balance.loc[name, "before"], row, "o", ms=9, color=plots.PALETTE["red"], label="before" if row == 0 else None)
    axes[1].plot(balance.loc[name, "after weighting"], row, "s", ms=9, color=plots.PALETTE["blue"], label="after weighting" if row == 0 else None)
for limit in (-0.1, 0.1):
    axes[1].axvline(limit, color="black", ls="--", lw=1)
axes[1].set_yticks([0, 1], balance.index)
axes[1].set_ylim(-0.6, 1.6)
axes[1].set_xlabel("standardised mean difference")
axes[1].set_title("Balance (dashed: 0.1)")
axes[1].legend(fontsize=9)
course.show(fig, "overlap_and_balance")

# %% [markdown]
# **What you see.** Left: for almost every propensity there are patients on both sides. Right: the large
# differences in age and smoking disappear after weighting.
#
# Balance can only be checked for what was *measured*. And the left picture shows overlap, nothing more. Austin (2009) points out that comparing the
# distributions of the propensity score does not tell whether its model is right. Use the balance for that.
#
# If there is little overlap, do not trust any of the three methods. Ask a narrower question, about the patients for whom both
# choices were really possible.

# %% [markdown]
# ## 7. How much goes through the mediator?
#
# Sometimes the path itself is the question. A drug changes the outcome. How much of that goes through the
# number of T cells? The total effect splits into two parts (eqs. (32.6)-(32.7)):
#
# $$\text{total} = \text{direct} + \text{indirect}$$
#
# In [linear models](../../../docs/terms/linear-regression.md) without [interaction](../../../docs/terms/interaction.md) the parts are easy. Let the drug change the mediator by $a$, and the mediator change the
# outcome by $b$. Then the indirect part is $a \cdot b$. The direct part is the
# coefficient of the drug when the mediator is in the model.
#
# There is a catch. A coin can decide who gets the drug, but no coin decides who has many T cells. Something else, say an
# infection, may change both the T cells and the outcome. We simulate a *[randomised](../../../docs/terms/randomisation.md)* trial with and without such a hidden cause.
# The truth is: direct 1, indirect 0.8 x 1.5 = 1.2.

# %%
n = 20_000
rows = {}
for name, strength in [("no hidden cause", 0), ("hidden cause of T cells and outcome", 1)]:
    infection = rng.normal(size=n)
    trial = pd.DataFrame({"A": rng.permutation(np.repeat([0, 1], n // 2))})                    # randomised
    trial["M"] = 0.8 * trial["A"] + strength * infection + rng.normal(size=n)
    trial["Y"] = 1.0 * trial["A"] + 1.5 * trial["M"] + strength * infection + rng.normal(size=n)
    a = smf.ols("M ~ A", trial).fit().params["A"]
    with_mediator = smf.ols("Y ~ A + M", trial).fit().params
    rows[name] = {"total": smf.ols("Y ~ A", trial).fit().params["A"], "direct": with_mediator["A"], "indirect (a x b)": a * with_mediator["M"]}
rows["truth"] = {"total": 2.2, "direct": 1.0, "indirect (a x b)": 1.2}
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** The total effect is right both times, because the drug was randomised. With the hidden cause the
# split is wrong: too much is given to the T cells, too little to the direct path.
#
# So a randomised trial does not make a mediation analysis safe. Richiardi et al. (2013) review this and
# two more sources of error. Module 56 shows how to give such an estimate an interval.

# %% [markdown]
# ## 8. What about causes that nobody measured?
#
# All methods of sections 3 to 6 assume that every confounder was measured. This cannot be tested. But we can ask: how strong would a hidden
# confounder have to be to explain our result completely? The answer is the **E-value** (VanderWeele and Ding 2017). For a risk ratio
# RR above 1 (eq. (32.8)):
#
# $$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR} - 1)}$$
#
# The hidden cause would need a risk ratio of at least this size with the treatment *and* with the outcome. For a risk ratio below 1, take 1/RR first.

# %%
# Saved in the course library as biostat/causal.py
def e_value(risk_ratio):
    """Strength (risk ratio) that a hidden confounder needs with both treatment and outcome to explain everything."""
    risk_ratio = max(risk_ratio, 1 / risk_ratio)                          # turn a protective effect round
    return risk_ratio + np.sqrt(risk_ratio * (risk_ratio - 1))


# %% [markdown]
# ### Example 3: A weak and a strong finding
#
# **Goal.** Study 1 finds a risk ratio of 1.2, study 2 finds 3, and study 3 finds 0.5. Which is the easiest to explain
# by a hidden confounder?

# %%
from biostat import causal

for risk_ratio in [1.2, 3, 0.5]:
    print(f"risk ratio {risk_ratio}: E-value {causal.e_value(risk_ratio):.2f}")

# %% [markdown]
# **What you see.** For the first study a hidden cause with risk ratios of 1.69 is enough. For the second it
# would need 5.45.
#
# **Why.** Many things (age, smoking, income) reach 1.7. Few reach 5.5. The third study gives 3.41, the same as a
# risk ratio of 2 would. The E-value says how strong a hidden cause must be. It does not say whether there is one.

# %% [markdown]
# ## 9. Think of the trial you would have liked to run
#
# Hernan and Robins (2016) recommend to describe first the randomised trial that would answer the question, and then to copy
# it with the data you have. Who could take part? What exactly is the treatment, and against what? When does the
# clock start? What is the outcome? A question that does not fit into such a plan is
# often not clear enough for any analysis.
#
# | Situation | Do this |
# |---|---|
# | before any analysis | draw the causal diagram and write down the trial you copy |
# | the variable causes treatment and outcome | adjust for it |
# | the variable lies between treatment and outcome | leave it out for the total effect |
# | the variable is an effect of treatment and outcome | never adjust, never select on it |
# | your samples passed a filter | ask what decides who passes |
# | many confounders | weighting or AIPW; check overlap and balance |
# | the question is "through what?" | mediation, with the hidden-cause problem stated |
# | confounders may be missing | say so, and give the E-value |
# | [batch effects](../../../docs/terms/batch-effect.md) | they are confounders: put the batch into the drawing (Module 19) |

# %% [markdown]
# ## What to take away
#
# 1. The causal drawing decides what to adjust for. The data and the p-values cannot.
# 2. Confounders repair, mediators change the question, colliders do damage.
# 3. Choosing samples is a form of adjusting.
# 4. Standardisation and weighting answer the same question with different models. AIPW needs only one of them
#    to be right.
# 5. Check overlap and balance before you look at the effect.
# 6. A randomised drug does not make its mediators randomised.
# 7. No method repairs a confounder that nobody measured. Say how strong it would have to be.
#
# ## Sources
#
# - Austin PC (2009). Balance diagnostics for comparing the distribution of baseline covariates between treatment groups in propensity-score matched samples. *Statistics in Medicine* 28(25):3083-3107. [doi](https://doi.org/10.1002/sim.3697)
# - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
# - Funk MJ, et al. (2011). Doubly robust estimation of causal effects. *American Journal of Epidemiology* 173(7):761-767. [doi](https://doi.org/10.1093/aje/kwq439)
# - Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
# - Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
# - Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)
# - Hernandez-Diaz S, Schisterman EF, Hernan MA (2006). The birth weight "paradox" uncovered? *American Journal of Epidemiology* 164(11):1115-1120. [doi](https://doi.org/10.1093/aje/kwj275)
# - Richiardi L, Bellocco R, Zugna D (2013). Mediation analysis in epidemiology: methods, interpretation and bias. *International Journal of Epidemiology* 42(5):1511-1519. [doi](https://doi.org/10.1093/ije/dyt127)
# - Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)
# - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
# - Westreich D, Greenland S (2013). The table 2 fallacy: presenting and interpreting confounder and modifier coefficients. *American Journal of Epidemiology* 177(4):292-298. [doi](https://doi.org/10.1093/aje/kws412)
#
# **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.ipynb).
