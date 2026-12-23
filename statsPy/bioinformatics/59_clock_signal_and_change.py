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
# # Module 59: Where clock signal comes from, and clocks measured over time
#
# **Curriculum link:** Topic 59, equations (59.1)-(59.7)
# ([Topic 59](../../../docs/topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md))
# **Assumes:** `14`, `31`, `53`, `54`.
# **Reading order:** step 57 of 74, about 105 minutes.
#
# **Next:** [Module 57 Reading real tool output](57_reading_tool_output.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 54 built a clock. This module asks what a clock measures and how
# to use one well. The questions come from recent papers:
#
# - Can a clock be built from **pure chance**? Meyer and Schumacher (2024)
#   built accurate clocks from simulated random changes. We see why.
# - Why do clocks **bend** at old ages, and why can a whole tissue be
#   predicted too old? A simple model of methylation as a two-state switch
#   (Okada 2024; Grosser and Metzler 2020) explains both.
# - Methylation also becomes more **variable** with age. Variably methylated
#   positions ([VMPs](../../../docs/terms/variably-methylated-position.md)) need a test for a change in [variance](../../../docs/terms/variance.md), not in mean
#   (Jacques et al. 2026; Phipson and Oshlack 2014 give a test for comparing
#   groups).
# - With **repeated** clock measurements, which time variable goes in the
#   model, and how well can a person's own pace be measured (Grossbach et al.
#   2024)?
# - Clocks from **single cells** average groups of cells into "[pseudocells](../../../docs/terms/pseudocell.md)"
#   (Li et al. 2025). Then the split into training and test must be by
#   [donor](../../../docs/terms/donor.md).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a clock from accumulated random change, eq. (59.1) | `sklearn.linear_model.ElasticNetCV` |
# | the two-state switch: saturation and tissue rates, eq. (59.2) | |
# | relative age across species, eq. (59.3) | |
# | a test for variance changing with age ([Breusch-Pagan](../../../docs/terms/breusch-pagan-test.md)), eq. (59.4); methylation [entropy](../../../docs/terms/entropy.md), eq. (59.5) | `statsmodels.stats.diagnostic.het_breuschpagan` |
# | repeated clocks: the time variable, and the reliability of a personal pace, eq. (59.6) | `statsmodels` `mixedlm` |
# | pseudocells and donor-level splits, eq. (59.7) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import warnings
import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions
import statsmodels.formula.api as smf    # statsmodels: mixed models
from statsmodels.stats.diagnostic import het_breuschpagan
from sklearn.linear_model import ElasticNetCV   # scikit-learn: cross-validated elastic net
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, testing       # course library

course.setup("59_clock_signal_and_change")
rng = np.random.default_rng(59)

# %% [markdown]
# ## 1. A clock from pure chance
#
# Start every person from the same **ground state**: 1,000 features with
# values drawn once between 0 and 1, like methylation levels at birth. Each
# year, add a small random change to every feature, independently, and keep
# the value between 0 and 1 (eq. (59.1)):
#
# $$x_j(k) = \min\big(1, \max\big(0,\ x_j(k-1) + \varepsilon_{jk}\big)\big), \qquad \varepsilon_{jk} \sim N(0, \sigma^2), \quad x_j(0) = g_j$$
#
# where $x_j(k)$ is feature $j$ after $k$ years, $g_j$ its ground state and
# $\sigma = 0.05$ (the value Meyer and Schumacher used). Nothing here is
# programmed: no feature has a direction. Can an [elastic net](../../../docs/terms/lasso-and-ridge-regression.md) still
# predict age?
#
# We simulate 600 people aged 1 to 100, train on 400 and test on 200. As a
# check, we repeat it **without** the limits at 0 and 1.

# %%
def random_change(ground, ages, sigma, rng, bounded=True):
    """Each person starts at `ground` and takes one random step per year of
    age (eq. (59.1)); with `bounded`, values are kept in [0, 1]."""
    X = np.tile(ground, (len(ages), 1))
    for year in range(1, ages.max() + 1):
        alive = ages >= year
        X[alive] += rng.normal(0, sigma, (alive.sum(), len(ground)))
        if bounded:
            np.clip(X, 0, 1, out=X)
    return X


ground = rng.uniform(0, 1, 1000)
ages = rng.integers(1, 101, 600)
train = np.arange(600) < 400
rows, fits = [], {}
for bounded in (True, False):
    X = random_change(ground, ages, 0.05, rng, bounded)
    clock = ElasticNetCV(l1_ratio=0.5, cv=5, max_iter=5000).fit(X[train], ages[train])
    predicted = clock.predict(X[~train])
    fits[bounded] = (X, predicted)
    rows.append({"values kept in [0, 1]": bounded, "features kept": np.sum(clock.coef_ != 0),
                 "test r": np.corrcoef(predicted, ages[~train])[0, 1],
                 "median absolute error (years)": np.median(np.abs(predicted - ages[~train]))})
course.show_table(pd.DataFrame(rows), digits=3)

# %%
X, predicted = fits[True]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
ax[0].scatter(ages[~train], predicted, s=8, color=plots.PALETTE["blue"])
ax[0].plot([0, 100], [0, 100], color=plots.PALETTE["grey"], linestyle="--")
ax[0].set_xlabel("age (years of random change)")
ax[0].set_ylabel("predicted age")
ax[0].set_title("A clock from random noise")
for (low, high), colour in zip([(0, 0.1), (0.45, 0.55), (0.9, 1)], ["red", "grey", "blue"]):
    features = (ground >= low) & (ground <= high)
    means = [X[ages == a][:, features].mean() for a in range(1, 101) if np.any(ages == a)]
    ax[1].plot([a for a in range(1, 101) if np.any(ages == a)], means, color=plots.PALETTE[colour],
               label=f"start between {low} and {high}")
ax[1].set_xlabel("age")
ax[1].set_ylabel("mean feature value")
ax[1].set_title("The limits turn spreading into drift")
ax[1].legend(fontsize=8)
course.show(fig, "clock_from_noise")

# %% [markdown]
# **What you see.** With the limits, the clock predicts age well from pure
# noise. Without them, it cannot: the elastic net keeps almost no features and
# predicts about the mean age for everyone. A random walk has the same mean at
# every age, and a linear clock can only use changes in the mean. Meyer and
# Schumacher (2024) report the same: no clock without the limits, an accurate
# one with them. The right panel shows the mechanism. Features that start near
# 0 or 1 cannot spread past the limit, so their mean moves inward year by
# year; features starting in the middle spread both ways and their mean stays
# put. Real methylation is bounded the same way, and young methylomes sit near
# 0 and 1 at most [CpGs](../../../docs/terms/cpg.md).
#
# So an accurate clock does not show that aging follows a programme; any
# accumulation of random change from a shared starting point produces one.
# Meyer and Schumacher also found that their noise-based clock responded to
# smoking and reprogramming, so a clock's response to an intervention can
# mean the intervention changed the amount of accumulated noise.

# %% [markdown]
# ## 2. A CpG as a two-state switch: why clocks bend
#
# A CpG on one DNA copy is methylated or not. Let it gain methylation at
# rate $a$ per year and lose it at rate $b$. The share $m(t)$ of methylated
# copies in a tissue then follows $dm/dt = a(1 - m) - bm$, whose solution
# is (eq. (59.2)):
#
# $$m(t) = \pi + (m_0 - \pi)\,e^{-(a + b)t}, \qquad \pi = \frac{a}{a + b}$$
#
# where $m_0$ is the level at birth and $\pi$ the level it settles at. The
# change is nearly linear while $(a + b)t$ is small and then **saturates**.
# A linear clock trained on adults aged 20 to 60 therefore expects more
# change after 60 than happens, and predicts old people too young.
#
# The rates also differ between tissues: a tissue that divides more often
# loses methylation faster (passive demethylation, Okada 2024). A clock
# applied to a tissue whose rates are higher than in its training tissue
# predicts the people in it too old, as a group.
#
# We simulate 200 CpGs with $a + b$ between 0.01 and 0.04 per year, settling
# levels near 0.1 or 0.9, people whose own rate varies by about 10%, and
# measurement noise.

# %%
n_cpg = 200
speed = rng.uniform(0.01, 0.04, n_cpg)                       # a + b
settle = np.where(rng.random(n_cpg) < 0.5, 0.1, 0.9)         # pi
start = np.where(settle < 0.5, rng.uniform(0.6, 0.9, n_cpg), rng.uniform(0.1, 0.4, n_cpg))


def switch_methylation(age, person_rate, tissue_rate, rng):
    """Eq. (59.2) per CpG and person, plus measurement noise (SD 0.02)."""
    t = (age * person_rate)[:, None]
    m = settle + (start - settle) * np.exp(-speed * tissue_rate * t)
    return m + rng.normal(0, 0.02, m.shape)


age_train = rng.uniform(20, 60, 500)
age_test = rng.uniform(20, 95, 500)
person = lambda n: rng.lognormal(0, 0.1, n)
B_train = switch_methylation(age_train, person(500), 1.0, rng)
B_test = switch_methylation(age_test, person(500), 1.0, rng)
B_tissue = switch_methylation(age_test, person(500), 1.3, rng)
switch_clock = ElasticNetCV(l1_ratio=0.5, cv=5, max_iter=5000).fit(B_train, age_train)
pred_test, pred_tissue = switch_clock.predict(B_test), switch_clock.predict(B_tissue)
bands = pd.cut(age_test, [20, 40, 60, 80, 95])
table = pd.DataFrame({"age band": bands, "same tissue": pred_test - age_test,
                      "tissue with 30% faster rates": pred_tissue - age_test})
course.show_table(table.groupby("age band", observed=True).mean().reset_index(), digits=2)

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.scatter(age_test, pred_test, s=6, color=plots.PALETTE["blue"], label="same tissue")
ax.scatter(age_test, pred_tissue, s=6, color=plots.PALETTE["orange"], alpha=0.6, label="tissue with faster rates")
ax.plot([20, 95], [20, 95], color=plots.PALETTE["grey"], linestyle="--")
ax.axvline(60, color=plots.PALETTE["light"], linestyle=":")
ax.set_xlabel("age")
ax.set_ylabel("predicted age")
ax.set_title("Saturation bends the clock after the training range (to 60)")
ax.legend(fontsize=8)
course.show(fig, "clock_bends")

# %% [markdown]
# **What you see.** The table gives the mean error (predicted minus true
# age) in each age band. Inside the training range (20 to 60) it is close
# to zero. After 60 the CpGs saturate, change less per year than the clock
# expects, and the old are predicted too young, more so the older they are.
# In the faster tissue the young and middle-aged are predicted about 9 years
# too old; at older ages saturation pulls the other way. Neither error is
# about the person: both come from the shape of eq. (59.2) and from where
# the clock was trained.
#
# Horvath's log-linear age transform (Module 54, eq. (54.2)) handles the
# fast change in childhood. Clocks across mammals go further and measure age
# **relative to the species' lifespan** (Lu et al. 2023, eq. (59.3)):
#
# $$\text{RelativeAge} = \frac{\text{Age} + G}{L + G}, \qquad \text{loglogAge} = -\log\big(-\log(\text{RelativeAge})\big)$$
#
# where $G$ is the gestation time and $L$ the maximum lifespan of the species
# (both in years). RelativeAge lies between 0 and 1; the double log maps it
# to the whole real line, so a [linear model](../../../docs/terms/linear-regression.md) can predict it.

# %%
species = {"human": {"gestation": 0.77, "lifespan": 122.5}, "mouse": {"gestation": 0.05, "lifespan": 4.0}}


def relative_age(age, gestation, lifespan):
    """Age relative to the species' lifespan (eq. (59.3))."""
    return (age + gestation) / (lifespan + gestation)


r_mouse = relative_age(2.0, **species["mouse"])
human_age = r_mouse * (species["human"]["lifespan"] + species["human"]["gestation"]) - species["human"]["gestation"]
print(f"a 2-year-old mouse: relative age {r_mouse:.3f}, loglogAge {-np.log(-np.log(r_mouse)):.3f}")
print(f"a human at the same relative age is {human_age:.1f} years old")

# %% [markdown]
# **What you see.** A 2-year-old mouse has lived about half of its maximum
# lifespan, the same relative age as a human of about 62. One clock can then
# be trained on many species at once.

# %% [markdown]
# ## 3. Variance that grows with age
#
# Some CpGs change their **mean** with age (differentially methylated
# positions, DMPs). Others keep their mean but become **more variable**
# between people (variably methylated positions, VMPs), which is what the
# random change of section 1 produces. A regression of methylation on age
# finds the first kind and misses the second.
#
# The **Breusch-Pagan test** asks whether the spread of the [residuals](../../../docs/terms/residual.md)
# depends on age. Fit the usual regression, then regress the squared
# residuals on age (eq. (59.4)):
#
# $$e_i^2 = \gamma_0 + \gamma_1\,\text{age}_i + u_i, \qquad \text{LM} = n R^2_{e^2} \sim \chi^2_1 \text{ under } H_0\!: \gamma_1 = 0$$
#
# where $e_i$ is person $i$'s residual from the first regression and
# $R^2_{e^2}$ the $R^2$ of the second. This version (Koenker's) does not
# assume normal errors. Jacques et al. (2026) looked for VMPs this way in 17
# tissues and found few, mostly different ones in each tissue.
#
# A summary per person is the **Shannon entropy** of the methylome (Hannum
# et al. 2013, eq. (59.5)):
#
# $$H_i = \frac{1}{N}\sum_{j=1}^N \Big[-\beta_{ij}\log_2\beta_{ij} - (1 - \beta_{ij})\log_2(1 - \beta_{ij})\Big]$$
#
# where $\beta_{ij}$ is the methylation level of CpG $j$ in person $i$ and $N$
# the number of CpGs. It is 0 when every CpG is fully methylated or
# unmethylated and 1 when every CpG is at 0.5: it measures how far the
# methylome has drifted from the clear on/off states.

# %%
# Saved in the course library as biostat/clocks.py
def breusch_pagan(y, x):
    """Koenker's Breusch-Pagan test of whether the residual variance of the
    regression of y on x changes with x (eq. (59.4)). Returns LM and p."""
    X = np.column_stack([np.ones(len(x)), x])
    residuals = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    e2 = residuals ** 2
    fitted = X @ np.linalg.lstsq(X, e2, rcond=None)[0]
    r2 = 1 - np.sum((e2 - fitted) ** 2) / np.sum((e2 - e2.mean()) ** 2)
    lm = len(y) * r2
    return lm, stats.chi2.sf(lm, X.shape[1] - 1)


def methylation_entropy(beta):
    """Shannon entropy per sample (rows) over CpGs (columns), eq. (59.5)."""
    b = np.clip(beta, 1e-6, 1 - 1e-6)
    return np.mean(-b * np.log2(b) - (1 - b) * np.log2(1 - b), axis=1)

# %%
n_people = 400
age = rng.uniform(20, 90, n_people)
kinds = np.repeat(["null", "mean changes (DMP)", "variance grows (VMP)", "both"], [1700, 100, 100, 100])
slope = np.where(np.isin(kinds, ["mean changes (DMP)", "both"]), rng.choice([-1, 1], len(kinds)) * 0.002, 0)
sd_growth = np.where(np.isin(kinds, ["variance grows (VMP)", "both"]), 0.0012, 0)
sd = 0.03 + np.outer(age - 20, sd_growth)
beta = 0.5 + np.outer(age - 55, slope) + rng.normal(0, 1, (n_people, len(kinds))) * sd

p_mean = np.array([stats.linregress(age, beta[:, j]).pvalue for j in range(len(kinds))])
p_var = np.array([breusch_pagan(beta[:, j], age)[1] for j in range(len(kinds))])
hit_mean, hit_var = testing.bh_adjust(p_mean) < 0.05, testing.bh_adjust(p_var) < 0.05
summary = pd.DataFrame({"kind": kinds, "found by the mean test": hit_mean, "found by Breusch-Pagan": hit_var})
course.show_table(summary.groupby("kind").mean().reset_index(), digits=2)

j = np.flatnonzero(kinds == "variance grows (VMP)")[0]
mine = breusch_pagan(beta[:, j], age)[0]
fit_j = smf.ols("y ~ age", data=pd.DataFrame({"y": beta[:, j], "age": age})).fit()
print(f"LM by hand {mine:.3f}; statsmodels het_breuschpagan {het_breuschpagan(fit_j.resid, fit_j.model.exog)[0]:.3f}")

# %%
on_off_start = rng.beta(0.2, 0.2, 1000)              # most CpGs near 0 or 1, as in young blood
entropy = methylation_entropy(random_change(on_off_start, ages, 0.02, rng))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
ax[0].scatter(age, beta[:, j], s=6, color=plots.PALETTE["purple"])
ax[0].set_xlabel("age")
ax[0].set_ylabel("methylation (beta)")
ax[0].set_title("A VMP: same mean, wider spread")
ax[1].scatter(ages, entropy, s=6, color=plots.PALETTE["green"])
ax[1].set_xlabel("age")
ax[1].set_ylabel("entropy H, eq. (59.5)")
ax[1].set_title(f"Entropy rises with drift (r = {np.corrcoef(ages, entropy)[0, 1]:.2f})")
course.show(fig, "variance_and_entropy")

# %% [markdown]
# **What you see.** The mean test finds the DMPs and the CpGs that change
# both ways, and misses the pure VMPs; Breusch-Pagan finds the VMPs and the
# "both" CpGs and not the pure DMPs. Each test answers its own question, so
# an aging study that wants both kinds runs both. The hand-made LM equals
# statsmodels' value. On the right, 1,000 CpGs start mostly near 0 or 1 and
# take the random steps of eq. (59.1) with $\sigma = 0.02$: entropy rises with
# age because the CpGs drift away from the clear on and off states. (With the
# [uniform](../../../docs/terms/uniform-distribution.md) start of section 1, values pile up at the limits instead and
# entropy falls with age: entropy depends on where CpGs start, not only on
# how much they changed.)

# %% [markdown]
# ## 4. A clock measured more than once
#
# Longitudinal studies measure epigenetic age (EA) at several visits.
# A [mixed model](../../../docs/terms/mixed-model.md) (Module 14) handles the repeated measures, but the
# **time variable** matters. Two choices are common: chronological age at
# each visit, or years since the first visit. Grossbach et al. (2024)
# compared the options by simulation and found the most accurate effects
# with chronological age as the time variable, in a mixed model or GEE.
#
# One reason is plain [confounding](../../../docs/terms/confounder.md). EA rises with age. If the exposed
# group was older at the first visit, "years since baseline" does not hold
# that difference, and the age gap is read as an effect of the exposure.
# Using age at each visit removes it. Analysing [age acceleration](../../../docs/terms/age-acceleration.md) (EAA, the
# residual of EA on age, Module 54) is the other common choice; we will see
# that it needs care when the exposure is related to age.
#
# A second question is how well a person's **own pace** (their slope of EA
# on time) can be measured. With visits at times $t_1, \dots, t_K$ and clock
# noise of variance $\sigma_e^2$, a person's fitted slope has variance
# $\sigma_e^2 / \sum_k (t_k - \bar t)^2$. If true paces vary with variance
# $\sigma_u^2$, the **reliability** of the fitted pace is (eq. (59.6)):
#
# $$R = \frac{\sigma_u^2}{\sigma_u^2 + \sigma_e^2 / \sum_k (t_k - \bar t)^2}$$
#
# the share of the fitted paces' variance that is real (Module 37), and the
# [correlation](../../../docs/terms/correlation.md) between fitted and true paces is $\sqrt R$.
#
# We simulate 1,500 people aged 40 to 70 at the first visit, visits at 0, 5
# and 10 years, and an exposure that raises EA by 2 years. Exposed people
# are older at the first visit. Clock noise has SD 2 years and true paces
# vary with SD 0.2 years per year.

# %%
n = 1500
baseline = rng.uniform(40, 70, n)
exposed = (rng.random(n) < 1 / (1 + np.exp(-(baseline - 55) / 8))).astype(float)
person_level, person_pace = rng.normal(0, 3, n), rng.normal(0, 0.2, n)


def visits(times, rng):
    """Long table of EA at each visit (true exposure effect 2 years)."""
    rows = []
    for k, t in enumerate(times):
        age_now = baseline + t
        ea = age_now + person_level + person_pace * t + 2 * exposed + rng.normal(0, 2, n)
        rows.append(pd.DataFrame({"id": np.arange(n), "years": t, "age": age_now, "exposed": exposed, "EA": ea}))
    return pd.concat(rows, ignore_index=True)


long = visits([0, 5, 10], rng)
long["EAA"] = smf.ols("EA ~ age", data=long).fit().resid
print(f"mean age at the first visit: exposed {baseline[exposed == 1].mean():.1f}, "
      f"unexposed {baseline[exposed == 0].mean():.1f}")
models = {"EA ~ exposed + age (chronological age)": "EA ~ exposed + age",
          "EA ~ exposed + years (time since baseline)": "EA ~ exposed + years",
          "EAA ~ exposed (age acceleration)": "EAA ~ exposed"}
rows = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for label, formula in models.items():
        fit = smf.mixedlm(formula, long, groups=long["id"]).fit()
        rows.append({"model (random intercept per person)": label, "exposure effect": fit.params["exposed"],
                     "SE": fit.bse["exposed"]})
course.show_table(pd.DataFrame(rows), digits=2)

# %%
# Saved in the course library as biostat/clocks.py
def pace_reliability(times, var_pace, var_noise):
    """Reliability of a person's fitted slope (eq. (59.6))."""
    times = np.asarray(times, dtype=float)
    return var_pace / (var_pace + var_noise / np.sum((times - times.mean()) ** 2))

# %%
rows = []
for label, times in [("3 visits over 10 years", [0, 5, 10]), ("6 visits over 10 years", [0, 2, 4, 6, 8, 10]),
                     ("3 visits over 20 years", [0, 10, 20])]:
    d = visits(times, rng)
    tc = np.asarray(times, dtype=float) - np.mean(times)
    ea = d["EA"].to_numpy().reshape(len(times), n)                    # visits x people
    fitted_pace = (tc @ (ea - ea.mean(axis=0))) / np.sum(tc ** 2)       # each person's least-squares slope
    rows.append({"design": label, "sum (t - mean t)^2": np.sum(tc ** 2),
                 "reliability, eq. (59.6)": pace_reliability(times, 0.2 ** 2, 2 ** 2),
                 "simulated corr(fitted, true)^2": np.corrcoef(fitted_pace, 1 + person_pace)[0, 1] ** 2})
course.show_table(pd.DataFrame(rows), digits=2)

# %% [markdown]
# **What you see.** Exposed people are about 8 years older at the first visit.
# With chronological age in the model, the exposure effect is close to the
# true 2 years. With years since baseline, it absorbs the age gap and is
# several times too large. EAA as the outcome gives too *small* an effect: the
# regression of EA on age that defines EAA sees that older people are more
# often exposed and gives part of the exposure effect to the age slope.
# (Grossbach et al. 2024 found that EA or EAA made little difference in their
# simulations; in ours the exposure is tied to age, and then it does.)
# Residualising only the outcome is not enough (the [Frisch-Waugh-Lovell](../../../docs/terms/frisch-waugh-lovell-theorem.md) rule
# of Module 53, eq. (53.10), residualises the exposure too). Put age and the
# exposure in the same model.
#
# In the second table, three visits over 10 years give a pace reliability
# of only about 0.3: most of the spread of fitted paces is clock noise. Six
# visits in the same 10 years help a little; the same three visits spread
# over 20 years help much more, because $\sum (t_k - \bar t)^2$ grows with
# the square of the follow-up time. The simulated values are close to eq.
# (59.6). With 1,500 people a squared correlation varies by about 0.02 from one
# simulation to the next, and the three designs share the same people, so
# their errors go in the same direction.
# Claims about who "ages faster" need long follow-up or a less noisy clock.

# %% [markdown]
# ## 5. Clocks from single cells: pseudocells and donor splits
#
# Single-cell RNA-seq counts are sparse: most genes have 0 reads in most
# cells. Li et al. (2025) built immune-cell clocks from **pseudocells**: for
# each donor and cell type, draw 15 cells at random, average each gene, and
# repeat 100 times. Averaging $c$ cells divides the cell-to-cell variance by
# $c$, but not the donor's own deviation (eq. (59.7)):
#
# $$\operatorname{Var}(\bar y_{\text{pseudocell}}) = \sigma^2_{\text{donor}} + \frac{\sigma^2_{\text{cell}}}{c}$$
#
# where $\sigma^2_{\text{donor}}$ is the variance between donors at the same
# age and $\sigma^2_{\text{cell}}$ the variance between cells of one donor.
# The 100 pseudocells of one donor share that donor's deviation, so they are
# not independent samples ([pseudoreplication](../../../docs/terms/pseudoreplication.md), Module 07). If pseudocells
# of the same donor fall on both sides of a random train/test split, the
# clock is tested on donors it has already seen (Module 31, leak number 2).
#
# We simulate 80 donors aged 20 to 80, 300 cells each, 400 genes of which 30
# change with age, build 100 pseudocells per donor, and compare a random
# split of pseudocells with a split by donor. Accuracy is judged per donor,
# from the mean prediction over the donor's test pseudocells.

# %%
n_donors, n_cells, n_genes = 80, 300, 400
donor_age = rng.uniform(20, 80, n_donors)
age_effect = np.r_[rng.choice([-1, 1], 30) * rng.uniform(0.01, 0.02, 30), np.zeros(n_genes - 30)]
baseline_log = rng.normal(-1, 0.5, n_genes)
donor_shift = rng.normal(0, 0.5, (n_donors, n_genes))       # each donor's own deviation
pseudo, pseudo_donor = [], []
for d in range(n_donors):
    log_mean = baseline_log + age_effect * (donor_age[d] - 50) + donor_shift[d]
    cells = np.log1p(rng.poisson(np.exp(log_mean), (n_cells, n_genes)))
    for _ in range(100):
        pseudo.append(cells[rng.choice(n_cells, 15, replace=False)].mean(axis=0))
        pseudo_donor.append(d)
pseudo, pseudo_donor = np.array(pseudo), np.array(pseudo_donor)
y = donor_age[pseudo_donor]

test_donors = rng.choice(n_donors, 24, replace=False)
splits = {"random split of pseudocells": rng.random(len(y)) < 0.3,
          "split by donor": np.isin(pseudo_donor, test_donors)}
rows, predictions = [], {}
for name, is_test in splits.items():
    model = ElasticNetCV(l1_ratio=0.5, cv=5, max_iter=5000).fit(pseudo[~is_test], y[~is_test])
    by_donor = pd.Series(model.predict(pseudo[is_test])).groupby(pseudo_donor[is_test]).mean()
    truth = donor_age[by_donor.index]
    predictions[name] = (truth, by_donor.to_numpy())
    rows.append({"split": name, "test donors": len(by_donor), "donors also in training":
                 len(np.intersect1d(by_donor.index, np.unique(pseudo_donor[~is_test]))),
                 "median absolute error (years)": np.median(np.abs(by_donor.to_numpy() - truth)),
                 "r": np.corrcoef(by_donor.to_numpy(), truth)[0, 1]})
course.show_table(pd.DataFrame(rows), digits=2)

fig, ax = plt.subplots(figsize=(6.5, 3.8))
for (name, (truth, pred)), colour in zip(predictions.items(), ["orange", "blue"]):
    ax.scatter(truth, pred, s=12, color=plots.PALETTE[colour], label=name)
ax.plot([20, 80], [20, 80], color=plots.PALETTE["grey"], linestyle="--")
ax.set_xlabel("donor age")
ax.set_ylabel("mean predicted age of the donor")
ax.set_title("Pseudocells of known donors flatter the clock")
ax.legend(fontsize=8)
course.show(fig, "pseudocell_split")

# %% [markdown]
# **What you see.** With a random split, every test donor also has
# pseudocells in training, and the clock has learned each donor's own
# deviation as part of "age": the error is small. Split by donor, the
# error is several times larger, and that is the honest number for a new
# person. The
# donor deviation $\sigma^2_{\text{donor}}$ of eq. (59.7) is the floor that
# no amount of averaging over cells removes.

# %% [markdown]
# ## What to take away
#
# 1. Random change from a shared starting point, kept between 0 and 1, is
#    enough to make an accurate clock (eq. (59.1)). Accuracy does not show
#    a programme.
# 2. Methylation saturates (eq. (59.2)), so a clock bends outside its
#    training ages, and a tissue with faster rates is predicted too old as a
#    whole. Across species, use age relative to lifespan (eq. (59.3)).
# 3. Test for changes in variance (Breusch-Pagan, eq. (59.4)) as well as in
#    mean; entropy (eq. (59.5)) summarises drift per person.
# 4. With repeated clocks, use chronological age as the time variable, in the
#    same model as the exposure, and check the reliability of personal paces
#    (eq. (59.6)) before ranking people by them.
# 5. Pseudocells of one donor are not independent (eq. (59.7)): split by
#    donor.
#
# ## Sources
#
# - Grossbach A, et al. (2024). Maximizing insights from longitudinal epigenetic age data: simulations, applications, and practical guidance. *Clinical Epigenetics* 16:187. [doi](https://doi.org/10.1186/s13148-024-01784-x)
# - Grosser K, Metzler D (2020). Modeling methylation dynamics with simultaneous changes in CpG islands. *BMC Bioinformatics* 21:115. [doi](https://doi.org/10.1186/s12859-020-3438-5)
# - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
# - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
# - Jacques M, et al. (2026). Meta-analysis of DNA methylation aging signatures in 17 human tissues. *Nature Aging* 6(7):1501-1515. [doi](https://doi.org/10.1038/s43587-026-01164-5)
# - Li W, et al. (2025). Single-cell immune aging clocks reveal inter-individual heterogeneity during infection and vaccination. *Nature Aging* 5(4):607-621. [doi](https://doi.org/10.1038/s43587-025-00819-z)
# - Lu AT, et al. (2023). Universal DNA methylation age across mammalian tissues. *Nature Aging* 3(9):1144-1166. [doi](https://doi.org/10.1038/s43587-023-00462-6)
# - Meyer DH, Schumacher B (2024). Aging clocks based on accumulating stochastic variation. *Nature Aging* 4(6):871-885. [doi](https://doi.org/10.1038/s43587-024-00619-x)
# - Okada D (2024). Application of a mathematical model to clarify the statistical characteristics of a pan-tissue DNA methylation clock. *GeroScience* 46(2):2001-2015. [doi](https://doi.org/10.1007/s11357-023-00949-5)
# - Phipson B, Oshlack A (2014). DiffVar: a new method for detecting differential variability with application to methylation in cancer and aging. *Genome Biology* 15:465. [doi](https://doi.org/10.1186/s13059-014-0465-4)
#
# **Next:** [Module 57 Reading real tool output](57_reading_tool_output.ipynb).
