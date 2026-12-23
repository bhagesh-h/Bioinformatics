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
# # Applied 45: Treatments that change over time
#
# **Curriculum link:** Topic 45, equations (45.1)-(45.4)
# ([Topic 45](../../../docs/topics/topic-45-longitudinal-and-time-varying-causal-inference.md))
# **Core modules used:** 14 (repeated measures), 28a (survival), 28b ([immortal time](../../../docs/terms/selection-bias-and-immortal-time.md)), 32 (cause and effect).
#
# **Reading order:** step 72 of 74, about 75 minutes.
# **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 32 a doctor decided *once* who gets a drug. We corrected for the reasons of the doctor, with weights or with a regression. In real life the doctor decides again at every visit, and looks at how the patient did since the last one.
#
# **A real case.** Zidovudine was an early drug against HIV. Hernan et al. (2000) looked at men who took it or not. The simple comparison said that the drug makes death 3.6 times as frequent. With a correction for the state of the patients at the start, it was still 2.3 times. But sicker men got the drug more often, and the drug changed how sick they were. With the method of this module the answer was 0.7: the drug *protects*.
#
# So a normal regression did not only miss the effect. It turned it round.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a marker that is [confounder](../../../docs/terms/confounder.md) and [mediator](../../../docs/terms/mediator.md) at once, eq. (45.1) | simulating two visits |
# | why no single regression works | four answers next to each other |
# | weights over time, eqs. (45.2)-(45.3) | logistic and weighted regression |
# | when weights get too large | effective sample size, truncation |
# | several states: healthy, relapse, death, eq. (45.4) | multiplying small matrices |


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

course.setup("45_longitudinal_causal")
rng = np.random.default_rng(45)

# %% [markdown]
# ## 1. Two visits
#
# At visit 0 a coin decides who gets the drug ($A_0$). Later we measure a blood marker ($L_1$); high is good. At visit 1 the doctor gives the drug ($A_1$) mainly to patients with a *low* marker. At the end we measure the health $Y$; high is good. The arrows are (eq. (45.1)):
#
# $$A_0 \to L_1 \to A_1 \to Y, \qquad L_1 \to Y, \qquad A_0 \to Y$$
#
# There is also something that nobody measured, $U$, for example the general fitness. It changes the marker and the health.

# %%
places = {"A0": (0, 0), "L1": (1.2, 1), "A1": (2.4, 0), "Y": (3.6, 1), "U": (2.4, 2)}
arrows = [("A0", "L1"), ("L1", "A1"), ("A1", "Y"), ("L1", "Y"), ("A0", "Y"), ("U", "L1"), ("U", "Y")]
fig, ax = plt.subplots(figsize=(7, 3.4))
for start, end in arrows:
    bend = "arc3,rad=0.35" if (start, end) == ("A0", "Y") else "arc3"
    colour = plots.PALETTE["grey"] if start == "U" else "black"
    ax.annotate("", xy=places[end], xytext=places[start], arrowprops={"arrowstyle": "-|>", "lw": 1.5, "color": colour, "shrinkA": 17, "shrinkB": 17, "connectionstyle": bend})
for name, (x, y) in places.items():
    ax.text(x, y, name, ha="center", va="center", fontsize=13, bbox={"boxstyle": "circle", "fc": "white", "ec": plots.PALETTE["orange" if name == "L1" else "blue" if name != "U" else "grey"], "lw": 2})
ax.set(xlim=(-0.4, 4), ylim=(-1.1, 2.4))
ax.axis("off")
course.show(fig, "two_visits")

# %% [markdown]
# **What you see.** The marker $L_1$ (orange) has two jobs:
#
# - It is a **confounder** for $A_1$: it decides who gets the second dose, and it changes $Y$. So we must adjust for it.
# - It is a **mediator** for $A_0$: a part of the effect of the first dose goes through it. So we must *not* adjust for it.
#
# In our simulation both doses have a true effect of 1.0. The second acts directly. The first acts by 0.2 directly and by 0.8 through the marker.

# %%
def chance(x):
    return 1 / (1 + np.exp(-x))

def two_visits(n):
    fitness = rng.normal(size=n)
    a0 = rng.binomial(1, 0.5, n)
    marker = 0.8 * a0 + 0.7 * fitness + rng.normal(0, 0.7, n)
    a1 = rng.binomial(1, chance(-1.2 * marker))
    health = 0.2 * a0 + 1.0 * a1 + 1.0 * marker + 0.7 * fitness + rng.normal(size=n)
    return a0, marker, a1, health

def fit(y, *columns, weights=None):
    """Slopes of a (weighted) regression of y on the columns."""
    root = np.sqrt(np.ones(len(y)) if weights is None else weights)
    x = np.column_stack([np.ones(len(y)), *columns])
    return np.linalg.lstsq(x * root[:, None], y * root, rcond=None)[0][1:]

a0, marker, a1, health = two_visits(20_000)
answers = {"ignore the marker": fit(health, a0, a1), "adjust for the marker": fit(health, a0, a1, marker)[:2]}
print(pd.DataFrame(answers, index=["first dose", "second dose"]).T.round(2).to_string())

# %% [markdown]
# **What you see.** Both regressions are wrong:
#
# - Without the marker, the *second* dose looks harmful, because the weak patients got it. The first dose comes out too small.
# - With the marker, the second dose is right (1.0). But now the *first* dose looks harmful, although it helps.
#
# **Why harmful, and not just 0.2?** Take two patients with the same marker, one with the first dose and one without. The one without the dose reached this marker alone, so this patient is probably fitter. We compare treated patients with fitter ones. The marker is a **[collider](../../../docs/terms/collider.md)** of the dose and the fitness (Module 32).

# %% [markdown]
# ## 2. Two ways out
#
# **Way 1: weights.** We want a world where the marker does not decide who gets the second dose. Each patient gets a weight (eq. (45.3)):
#
# $$SW_i = \prod_{t} \frac{\Pr(A_t = a_{it} \mid \text{earlier doses})}{\Pr(A_t = a_{it} \mid \text{earlier doses, markers})}$$
#
# where $a_{it}$ is the dose that patient $i$ really got at visit $t$. A patient who got a dose that was unlikely for this marker counts more. In the weighted data the marker does not predict the dose any more. Then a simple regression without the marker is enough. This is a **marginal structural model** (eq. (45.2), Robins et al. 2000):
#
# $$\mathbb E[Y^{\bar a}] = \beta_0 + \beta_1\,(a_0 + a_1)$$
#
# where $Y^{\bar a}$ is the health that we would see if everybody got the doses $\bar a = (a_0, a_1)$. Below we give each dose its own $\beta$.
#
# **Way 2: the g-formula.** Follow the arrows. First ask how the dose changes the marker, then how the marker changes the health, and put both together.

# %%
def stabilised_weights(dose, earlier, everything):
    top, bottom = causal.propensity_scores(dose, earlier), causal.propensity_scores(dose, everything)
    return np.where(dose == 1, top / bottom, (1 - top) / (1 - bottom))

weights = stabilised_weights(a1, np.column_stack([a0]), np.column_stack([a0, marker]))
answers["weights"] = fit(health, a0, a1, weights=weights)
direct_0, direct_1, from_marker = fit(health, a0, a1, marker)
answers["g-formula"] = np.array([direct_0 + fit(marker, a0)[0] * from_marker, direct_1])
table = pd.DataFrame(answers, index=["first dose", "second dose"]).T
print(table.round(2).to_string())

fig, ax = plt.subplots(figsize=(8, 3.2))
for j, colour in enumerate(("blue", "orange")):
    ax.scatter(table.iloc[:, j], np.arange(4) + 0.16 * j - 0.08, s=70, color=plots.PALETTE[colour], label=table.columns[j])
ax.axvline(1, color="black", ls="--", label="truth")
ax.set_yticks(range(4), table.index)
ax.invert_yaxis()
ax.set_xlabel("estimated effect")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "four_answers")

# %% [markdown]
# **What you see.** Both new ways find 1.0 for both doses. They use different models: the weights need a model for the *doctor* (who gets the drug?), the g-formula a model for the *patient* (how do marker and health develop?). If they disagree, one of the models is wrong. Daniel et al. (2013) explain both step by step, and a third one.
#
# ### Example 1: A weight by hand
#
# **Goal.** In general half of the patients get the second dose. For the low marker of one patient, 80% get it. What is the weight if this patient got the dose, and if not?

# %%
print(f"with the dose {0.5 / 0.8:.3f}, without {0.5 / 0.2:.1f}")

# %% [markdown]
# **What you see.** 0.625 and 2.5. Patients with a low marker and *without* the dose are rare. Each of them speaks for 2.5 people.

# %% [markdown]
# ## 3. Many visits
#
# Now six visits. At each one the doctor looks at the marker. Each dose lifts the marker by 0.2, and the lift stays. So the truth is 0.2 per dose. We repeat a study with 1000 patients 200 times.

# %%
def study(strength, n=1000, visits=6):
    """`strength`: how much the marker decides about the dose. Returns the effect per dose in four ways, and the weights."""
    marker, rows = rng.normal(0, 0.5, n), []
    before = np.zeros(n)
    for visit in range(visits):
        dose = rng.binomial(1, chance(-strength * marker))
        rows.append(np.column_stack([dose, before, np.full(n, visit), marker]))
        marker, before = marker + 0.2 * dose + rng.normal(0, 0.3, n), dose
    health = marker + rng.normal(0, 0.5, n)
    long = np.vstack(rows)                                                              # one row for each patient and visit
    weights = np.prod(stabilised_weights(long[:, 0], long[:, 1:3], long[:, 1:4]).reshape(visits, n), axis=0)
    doses = sum(row[:, 0] for row in rows)
    cut = np.clip(weights, *np.quantile(weights, [0.01, 0.99]))
    return [fit(health, doses)[0], fit(health, doses, rows[0][:, 3])[0], fit(health, doses, rows[-1][:, 3])[0], fit(health, doses, weights=weights)[0],
            fit(health, doses, weights=cut)[0], weights.sum() ** 2 / np.sum(weights ** 2), weights.max()]

names = ["simple comparison", "adjust for the first marker", "adjust for the last marker", "weights", "weights, truncated", "effective patients", "largest weight"]
strengths = [0.5, 1, 2]
results = {s: pd.DataFrame([study(s) for _ in range(200)], columns=names) for s in strengths}
print(results[1][names[:4]].agg(["mean", "std"]).T.round(2).to_string())

# %% [markdown]
# **What you see.** The truth is 0.2 per dose.
#
# - The simple comparison says that the drug is harmful.
# - After a correction for the first marker, it seems to have no effect. The doctor used the later markers too.
# - After a correction for the last marker, the effect is also almost gone. This marker already contains what the drug did.
# - The weights give about 0.19, nearly the truth. The price: this estimate varies most from study to study.
#
# It is the same pattern as in the study of zidovudine: harmful, less harmful, and only with weights the right direction.

# %% [markdown]
# ## 4. When the weights get too large
#
# Weights are multiplied over the visits. If the marker nearly decides the dose, some patients get a huge weight, and the result hangs on a few people. A simple number shows this, the **effective sample size**:
#
# $$n_{\text{eff}} = \frac{(\sum_i w_i)^2}{\sum_i w_i^2}$$
#
# where $w_i$ is the weight of patient $i$. A common repair is to **truncate**: weights above the 99th percentile are set to this value, and the same at the lower end.

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
for j, (name, colour) in enumerate([("weights", "red"), ("weights, truncated", "blue")]):
    boxes = axes[0].boxplot([results[s][name] for s in strengths], positions=np.arange(3) + 0.35 * j, widths=0.3, showfliers=False, patch_artist=True, medianprops={"color": "black"})
    for box in boxes["boxes"]:
        box.set_facecolor(plots.PALETTE[colour])
    axes[0].plot([], [], color=plots.PALETTE[colour], lw=8, label=name)
axes[0].axhline(0.2, color="black", ls="--", label="truth")
axes[0].set_xticks(np.arange(3) + 0.175, strengths)
axes[0].set(xlabel="how much the marker decides", ylabel="effect per dose")
axes[0].legend()
axes[1].bar(range(3), [results[s]["effective patients"].mean() for s in strengths], color=plots.PALETTE["purple"])
axes[1].set_xticks(range(3), strengths)
axes[1].set(xlabel="how much the marker decides", ylabel="effective patients (of 1000)")
course.show(fig, "large_weights")
print(pd.DataFrame({s: results[s][names[3:]].mean() for s in strengths}).round(2).to_string())

# %% [markdown]
# **What you see.** If the marker decides only a little (0.5), the weights work well, and the 1000 patients are worth about 800. If it nearly decides alone (2), they are worth only about 140, the largest weight is around 100, and the estimate is only half of the truth. Almost nobody with a high marker gets the drug, so the data do not contain the answer. More patients help only slowly.
#
# Truncation makes the boxes smaller, but it moves them away from the truth: a part of the confounding comes back.
#
# Cole and Hernan (2008) describe truncation as this kind of trade: more precise, but with a little more [bias](../../../docs/terms/bias.md). They ask to check the weights always: their average should be near 1, and the largest should not be extreme. The method also needs that everybody has a real chance to get *and* not to get the drug (**positivity**), and that all reasons of the doctor were measured. The $U$ in our figure was harmless only because the doctor did not know it.
#
# ### Example 2: Effective sample size by hand
#
# **Goal.** Four patients have the weights 1, 1, 1 and 5. How many patients is this worth?

# %%
w = np.array([1, 1, 1, 5])
print(f"{w.sum() ** 2 / np.sum(w ** 2):.1f}")

# %% [markdown]
# **What you see.** 2.3. One patient dominates.

# %% [markdown]
# ## 5. More than two states
#
# In survival analysis (Module 28a) a patient moves once, from alive to dead. Often there is a state between: healthy, **relapse**, death. Each arrow has its own [hazard](../../../docs/terms/hazard-and-hazard-ratio.md) (eq. (45.4)):
#
# $$\lambda_{gh}(t) = \lim_{\Delta\to 0}\frac{\Pr(X_{t+\Delta} = h \mid X_t = g)}{\Delta}$$
#
# where $X_t$ is the state at time $t$, and $g$ and $h$ are two states. In words: how fast do the patients who are now in $g$ move to $h$?
#
# We simulate 3000 patients. Healthy patients relapse at a rate of 0.3 per year and die at 0.1. After a relapse they die at 0.3, so three times as fast. We observe each patient for 2 to 8 years.

# %%
n = 3000
to_relapse, to_death, end = rng.exponential(1 / 0.3, n), rng.exponential(1 / 0.1, n), rng.uniform(2, 8, n)
leave = np.minimum(np.minimum(to_relapse, to_death), end)                               # the healthy time is over
relapsed = to_relapse == leave
died_healthy = to_death == leave
death_later = leave + rng.exponential(1 / 0.3, n)
last = np.where(relapsed, np.minimum(death_later, end), leave)
died_after = relapsed & (death_later <= end)

rates = pd.Series({"healthy to relapse": relapsed.sum() / leave.sum(), "healthy to death": died_healthy.sum() / leave.sum(),
                   "relapse to death": died_after.sum() / (last - leave)[relapsed].sum()})
print(rates.round(2).to_string())
wrong = (died_after.sum() / last[relapsed].sum()) / (died_healthy.sum() / last[~relapsed].sum())
print(f"death after a relapse is {rates.iloc[2] / rates.iloc[1]:.1f} times as fast; if we compare 'ever relapsed' with 'never': {wrong:.1f} times")

# %% [markdown]
# **What you see.** The rate of an arrow is the number of moves divided by the years that the patients spent in the starting state. All three come out right.
#
# The last number is a mistake that is easy to make. A patient who relapses in year 4 was *healthy* for 4 years. If we count these years to the relapse group, it looks much safer than it is. In that time these patients could not die, because then they would never have relapsed: **immortal time** (Module 28b; Suissa 2008).
#
# ### Example 3: A rate by hand
#
# **Goal.** 40 patients relapsed. Together we followed them for 60 years after the relapse, and 18 died. How fast do they die?

# %%
print(f"{18 / 60:.2f} per year")

# %% [markdown]
# **What you see.** 0.30 per year. Note that 18 of 40 (45%) would be a wrong answer: it does not say in how much time.
#
# For the patient the important question is: where will I be after five years? We go through all moves in the order of time. At each one we multiply the current shares with a small matrix that moves a part of the patients. This is the **Aalen-Johansen** method. With only one arrow it is the [Kaplan-Meier curve](../../../docs/terms/kaplan-meier-curve.md) (Module 28a). Putter et al. (2007) give a tutorial.

# %%
moves = np.concatenate([np.column_stack([leave[relapsed], np.full(relapsed.sum(), 0), np.full(relapsed.sum(), 1)]),
                        np.column_stack([leave[died_healthy], np.full(died_healthy.sum(), 0), np.full(died_healthy.sum(), 2)]),
                        np.column_stack([last[died_after], np.full(died_after.sum(), 1), np.full(died_after.sum(), 2)])])
moves = moves[np.argsort(moves[:, 0])]
shares = np.zeros((len(moves) + 1, 3))
shares[0, 0] = 1                                                                        # all start healthy
for row, (time, start, target) in enumerate(moves):
    start, target = int(start), int(target)
    at_risk = np.sum(leave >= time) if start == 0 else np.sum(relapsed & (leave < time) & (last >= time))
    step = np.eye(3)
    step[start, start], step[start, target] = 1 - 1 / at_risk, 1 / at_risk
    shares[row + 1] = shares[row] @ step

time = np.append(0, moves[:, 0])
fig, ax = plt.subplots(figsize=(8, 4))
ax.stackplot(time, shares.T, labels=["healthy", "relapse", "dead"], colors=[plots.PALETTE[c] for c in ("green", "orange", "grey")], alpha=0.8, step="post")
healthy = np.exp(-0.4 * time)
ax.plot(time, healthy, color="black", ls="--", label="truth")
ax.plot(time, healthy + 3 * (np.exp(-0.3 * time) - np.exp(-0.4 * time)), color="black", ls="--")
ax.set(xlabel="years", ylabel="part of the patients", xlim=(0, 7), ylim=(0, 1))
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "three_states")
after_five = shares[np.searchsorted(time, 5) - 1]
print("after five years: " + ", ".join(f"{name} {share:.0%}" for name, share in zip(["healthy", "relapse", "dead"], after_five)))

# %% [markdown]
# **What you see.** The coloured areas follow the dashed lines, which are the truth. Read a vertical line at five years: it shows how many patients are in each state, also if many were not observed that long.

# %% [markdown]
# ## 6. What to do when
#
# | Situation | Do this |
# |---|---|
# | one treatment decision | Module 32 |
# | treatment changes, and a marker reacts to it and decides about the next dose | weights or the g-formula, not a normal regression |
# | very large weights | show their distribution, truncate with a rule that you state, or ask a smaller question |
# | patients drop out for a reason | weights for dropping out work in the same way, if the reason was measured. If not, they fail too: Geng et al. (2012) had to trace the lost patients of an HIV clinic to get the right answer |
# | "patients who later ..." | the group starts when the event happens, not before |
# | relapse, recovery, second treatment | several states, a rate for each arrow |
# | any question about treatment from old records | write down the trial that you would like to run, then copy it (Hernan and Robins 2016) |

# %% [markdown]
# ## What to take away
#
# 1. A marker can be confounder and mediator at the same time. Then no single regression is right.
# 2. Weights remove the reasons of the doctor and leave the effect of the drug alone.
# 3. Look at the weights before you look at the result.
# 4. The method helps only against reasons that were measured.
# 5. Count the time in the state in which it was spent.
#
# ## Sources
#
# - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
# - Daniel RM, Cousens SN, De Stavola BL, Kenward MG, Sterne JAC (2013). Methods for dealing with time-dependent confounding. *Statistics in Medicine* 32(9):1584-1618. [doi](https://doi.org/10.1002/sim.5686)
# - Geng EH, et al. (2012). A causal framework for understanding the effect of losses to follow-up on epidemiologic analyses in clinic-based cohorts: the case of HIV-infected patients on antiretroviral therapy in Africa. *American Journal of Epidemiology* 175(10):1080-1087. [doi](https://doi.org/10.1093/aje/kwr444)
# - Hernan MA, Brumback B, Robins JM (2000). Marginal structural models to estimate the causal effect of zidovudine on the survival of HIV-positive men. *Epidemiology* 11(5):561-570. [doi](https://doi.org/10.1097/00001648-200009000-00012)
# - Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)
# - Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state models. *Statistics in Medicine* 26(11):2389-2430. [doi](https://doi.org/10.1002/sim.2712)
# - Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in epidemiology. *Epidemiology* 11(5):550-560. [doi](https://doi.org/10.1097/00001648-200009000-00011)
# - Suissa S (2008). Immortal time bias in pharmaco-epidemiology. *American Journal of Epidemiology* 167(4):492-499. [doi](https://doi.org/10.1093/aje/kwm324)
#
# **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.ipynb).
