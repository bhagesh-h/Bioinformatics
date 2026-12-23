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
# # Case study 4: Answer a causal question from observational data
#
# **Curriculum link:** Topics 11, 15, 32, 34
# ([Topic 32](../../../docs/topics/topic-32-causal-inference-for-observational-bioinformatics.md))
# **Core modules used:** 11 (regression), 32 (causes), 34 (checks).
#
# **Reading order:** step 41 of 72, about 45 minutes.
# **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In C3 we asked whether a model *predicts*. Now we ask whether a drug *works*. Module 32 gave us the tools: causal diagrams, adjustment, weights, the [E-value](../../../docs/terms/e-value-sensitivity-analysis.md). Here we use them all on one question, in the order in which you would use them in a real study.
#
# **Why care?** Observational studies suggested that women who take hormones after the menopause have *fewer* heart attacks. A large [randomised](../../../docs/terms/randomisation.md) trial then found *more*. Hernan et al. (2008) analysed the data of one of the observational studies again, but this time like a trial: they compared women who *started* the therapy with women who did not. Now the results were similar to the trial. So the plan of the analysis matters as much as the data.
#
# **The question.** A registry has 4,000 patients. Some got drug A, the others did not. **Does drug A raise the biomarker after three months?** For each patient we have:
#
# | Column | Measured |
# |---|---|
# | severity, age, biomarker at the start | *before* the treatment |
# | treated or not | - |
# | side effects | *after* the treatment |
# | biomarker after three months | the outcome |

# %% [markdown]
# ## What you will learn
#
# | Step | Tool |
# |---|---|
# | 1. Ask the question as if it were a trial | a short table |
# | 2. Draw what causes what | causal diagram |
# | 3. Compare the groups before the treatment | standardised difference |
# | 4. Adjust, in more than one way | regression, weights |
# | 5. Know what *not* to adjust for | side effects as a trap |
# | 6. Ask what could still be wrong | E-value, a hidden cause |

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
from biostat import causal, plots                # course library

course.setup("C4_causal_question")
rng = np.random.default_rng(4)

# %% [markdown]
# ## 1. The trial that we would like to do
#
# Before touching the data, describe the experiment that would answer the question (Module 32):
#
# | Part | The ideal trial | Our registry |
# |---|---|---|
# | Who | patients with the disease | the same |
# | Treatment | a coin decides: drug A or not | **the doctor decides** |
# | Start | the day of the coin toss | the day of the decision |
# | Outcome | biomarker after three months | the same |
#
# Only one row is different, but it is the important one. Doctors do not toss coins. They give the drug to the patients who need it most.
#
# ## 2. Draw what causes what
#
# We write down what doctors and biologists tell us. Severity, age and the first biomarker value influence both the decision and the outcome. The drug can cause side effects. Patients who are **frail** also have more side effects, and a lower biomarker later. Frailty is not in the registry.
#
# In the drawings: $A$ is the drug, $Y$ the outcome, $S$ the severity (age and the first biomarker have the same arrows), $E$ the side effects, $F$ the frailty.

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
plots.causal_diagram(axes[0], {"A": (0, 0), "Y": (2, 0), "S": (1, 1)}, [("S", "A"), ("S", "Y"), ("A", "Y")], highlight="S", title="before the treatment: adjust")
plots.causal_diagram(axes[1], {"A": (0, 0), "Y": (2, 0), "E": (0.5, 1), "F": (1.8, 1)}, [("A", "E"), ("F", "E"), ("F", "Y"), ("A", "Y")], highlight="E", title="after the treatment: do not adjust")
course.show(fig, "two_diagrams")

# %% [markdown]
# **What you see.** Left: severity is a **[confounder](../../../docs/terms/confounder.md)**. It opens a second path between drug and outcome, and we must close it. Right: side effects are a **[collider](../../../docs/terms/collider.md)**. Two arrows end there. The path through it is closed, as long as we leave it alone.
#
# Now we make the registry. In our made-up world the drug really raises the biomarker by **1**. We will see which analysis finds this number.

# %%
def registry(rng, n=4000, doctors_see_frailty=0.0):
    """One registry. The true effect of the drug is +1."""
    severity, age, frailty = rng.normal(0, 1, n), rng.normal(60, 10, n), rng.normal(0, 1, n)
    before = 5 - 0.8 * severity + rng.normal(0, 1, n)
    chance = 1 / (1 + np.exp(0.3 - 1.2 * severity - 0.02 * (age - 60) - doctors_see_frailty * frailty))
    treated = rng.binomial(1, chance)
    side_effects = rng.binomial(1, 1 / (1 + np.exp(1.5 - 1.5 * treated - 1.5 * frailty)))
    after = before + 1.0 * treated - 1.5 * severity - 0.02 * (age - 60) - 1.0 * frailty + rng.normal(0, 1, n)
    return pd.DataFrame({"severity": severity, "age": age, "before": before, "treated": treated, "side_effects": side_effects, "after": after})

data = registry(rng)
print(data.groupby("treated").mean().round(2).assign(patients=data.treated.value_counts()).to_string())

# %% [markdown]
# **What you see.** At the start, the treated patients were much sicker, and their biomarker was lower. After three months their biomarker is **still lower** than in the others. Someone who compares only the last column says: "The drug is harmful."

# %% [markdown]
# ## 3. Are the groups comparable? Then adjust
#
# The **standardised difference** shows for each variable how far the two groups are apart, in [standard deviations](../../../docs/terms/standard-deviation.md). Values below about 0.1 are usually seen as small. We compute it before and after **weighting**. Weighting makes patients who got an unlikely treatment count more (Module 32), so that both groups look like the whole registry.

# %%
baseline = ["severity", "age", "before"]
chance = causal.propensity_scores(data.treated, data[baseline])
weights = causal.treatment_weights(data.treated, chance)
balance = pd.DataFrame({"raw": [causal.standardised_difference(data[v], data.treated) for v in baseline],
                        "weighted": [causal.standardised_difference(data[v], data.treated, weights) for v in baseline]}, index=baseline)
print(balance.round(2).to_string())

fig, axes = plt.subplots(1, 2, figsize=(12, 3.6))
for value, colour, label in [(0, "blue", "not treated"), (1, "red", "treated")]:
    axes[0].hist(chance[data.treated == value], 40, range=(0, 1), alpha=0.6, color=plots.PALETTE[colour], label=label)
axes[0].set(xlabel="chance of getting the drug (propensity score)", ylabel="patients")
axes[0].legend()
axes[1].plot(balance.raw, range(3), "o", color=plots.PALETTE["red"], label="raw")
axes[1].plot(balance.weighted, range(3), "o", color=plots.PALETTE["blue"], label="weighted")
axes[1].axvspan(-0.1, 0.1, color=plots.PALETTE["light"], alpha=0.5, lw=0)
axes[1].set_yticks(range(3), ["severity", "age", "biomarker before"])
axes[1].set(xlabel="standardised difference", ylim=(-0.5, 2.5))
axes[1].legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "overlap_and_balance")

# %% [markdown]
# **What you see.** Left: there are treated and untreated patients at nearly every chance. This **overlap** is needed: without it there is nobody to compare with. Right: raw, the severity differs by about one standard deviation. After weighting, all differences are close to zero.
#
# Austin and Stuart (2015) reviewed published studies with such weights. In the most recent year, most of them did not report this check. It costs one line.
#
# ## 4. Estimate the effect in more than one way
#
# The function `average_effects` (Module 32) gives the raw difference and three adjusted answers. **Standardisation** uses a model of the outcome. **Weighting** uses a model of the doctors' decision. **AIPW** uses both, and is right if at least one of the two models is right.

# %%
estimates = causal.average_effects(data.after, data.treated, data[baseline], data[baseline])
print(pd.Series(estimates).round(2).to_string())

# %% [markdown]
# **What you see.** The raw difference is negative, the three adjusted answers are positive and close to the truth, 1. The sign was wrong! With 4,000 patients the wrong answer is also very *precise*. A large sample does not help against confounding.
#
# ### Example 1: Which method is steadier?
#
# **Goal.** One registry gives one number for each method. We make 200 registries, to see how much the methods scatter.

# %%
repeats = pd.DataFrame([causal.average_effects(d.after, d.treated, d[baseline], d[baseline]) for d in (registry(rng) for _ in range(200))])
print(repeats.agg(["mean", "std"]).round(3).to_string())
fig, ax = plt.subplots(figsize=(8, 3.4))
for row, (name, colour) in enumerate(zip(repeats, ("red", "blue", "orange", "green"))):
    ax.scatter(repeats[name], row + rng.uniform(-0.25, 0.25, 200), s=8, color=plots.PALETTE[colour])
ax.axvline(1, color="black", ls="--")
ax.set_yticks(range(4), repeats.columns)
ax.invert_yaxis()
ax.set(xlabel="estimated effect, one dot for each registry (dashed: truth)")
course.show(fig, "four_methods")

# %% [markdown]
# **What you see.** The raw difference is wrong in *every* registry. The three others are right on average. Weighting scatters most, because a few patients have large weights, and then much depends on them. Cole and Hernan (2008) describe the choice: cutting off large weights makes the result steadier, but lets some confounding back in.

# %% [markdown]
# ## 5. The trap: adjust for everything
#
# The registry also has side effects. "More variables are safer," says a reviewer. We add them to the adjustment.

# %%
def drug_effect(d, columns):
    return causal.average_effects(d.after, d.treated, d[columns], d[columns])["standardisation"]

with_trap = np.array([(drug_effect(d, baseline), drug_effect(d, baseline + ["side_effects"])) for d in (registry(rng) for _ in range(200))])
print(f"average of 200 registries: baseline only {with_trap[:, 0].mean():.2f}, with side effects {with_trap[:, 1].mean():.2f}")

# %% [markdown]
# **What you see.** With the side effects in the model, the drug looks clearly *better* than it is.
#
# **Why?** Look at patients **with** side effects. There are two reasons to have them: the drug, or being frail. Those without the drug must have another reason, so they are more often frail. The untreated patients in this group look bad because they are frail, and the drug looks good next to them. We opened a path that was closed.
#
# The rule: **do not adjust for what happens after the treatment** when you want the whole effect of the treatment.

# %% [markdown]
# ## 6. What could still be wrong?
#
# We adjusted for all that we measured. But perhaps doctors also see something that is not in the registry. We cannot test this with the data. Two things help.
#
# **First, the E-value** (VanderWeele and Ding 2017): how strong must a hidden confounder be, to explain the *whole* effect? It works with risk ratios. For a continuous outcome they give an approximation: divide the effect by the SD of the outcome to get $d$, then
#
# $$
# \text{RR} \approx e^{0.91\,d}, \qquad \text{E-value} = \text{RR} + \sqrt{\text{RR}\,(\text{RR} - 1)}
# $$
#
# We compute it for the estimate and for the end of the 95% interval that is closer to zero, as they advise.

# %%
estimate, error = estimates["AIPW"], repeats["AIPW"].std()
for label, value in [("estimate", estimate), ("lower end of the interval", estimate - 1.96 * error)]:
    d = value / data.after.std()
    print(f"{label}: effect {value:.2f}, d = {d:.2f}, RR = {np.exp(0.91 * d):.2f}, E-value = {causal.e_value(np.exp(0.91 * d)):.1f}")

# %% [markdown]
# **What you see.** The E-value is about 2. A hidden cause would have to double both the chance of getting the drug and the risk of a bad outcome, *in addition* to severity, age and the first biomarker. Is there such a cause? That is a question for doctors, not for statistics.
#
# **Second, try it in a simulation.** Now the doctors see that a patient is frail, and give the drug to frail patients more often. The registry does not record frailty.

# %%
seen = [registry(rng, doctors_see_frailty=0.8) for _ in range(200)]
hidden = np.mean([causal.average_effects(d.after, d.treated, d[baseline], d[baseline])["AIPW"] for d in seen])
one = seen[0]
w = causal.treatment_weights(one.treated, causal.propensity_scores(one.treated, one[baseline]))
print(f"average estimate with a hidden confounder: {hidden:.2f} (truth 1)")
print("weighted standardised differences:", {v: round(float(abs(causal.standardised_difference(one[v], one.treated, w))), 2) for v in baseline})

# %% [markdown]
# **What you see.** The estimate is now far too small, and **the balance table still looks fine**. It can only show variables that were measured. No check of the data warns us.

# %% [markdown]
# ## 7. How to report it
#
# > *We compared patients who started drug A with patients who did not, in a registry of 4,000 patients. Before the analysis we chose severity, age and the biomarker at the start as confounders. After weighting, all standardised differences were below 0.1. The drug raised the biomarker by about 1 unit (AIPW). Three methods agreed. We did not adjust for side effects, because they come after the treatment. A hidden confounder would need a risk ratio of about 2 with both the treatment and the outcome to explain the result. Frailty was not recorded and could be such a cause.*

# %% [markdown]
# ## What to take away
#
# 1. Write down the trial that you would like to do. Compare it with your data.
# 2. Decide with a diagram what to adjust for, before you look at results.
# 3. Adjust for causes of the treatment and the outcome. Do not adjust for what comes after the treatment.
# 4. Check overlap and balance. Use more than one method.
# 5. Say which hidden cause could destroy the result, and how strong it must be.
#
# ## Sources
#
# - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
# - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
# - Hernan MA, et al. (2008). Observational studies analyzed like randomized experiments: an application to postmenopausal hormone therapy and coronary heart disease. *Epidemiology* 19(6):766-779. [doi](https://doi.org/10.1097/EDE.0b013e3181875e61)
# - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
#
# **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.ipynb).
