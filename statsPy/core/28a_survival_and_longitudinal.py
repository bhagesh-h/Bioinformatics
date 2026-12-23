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
# # Module 28a: Longitudinal data and survival analysis
#
# **Curriculum link:** Topic 28, equations (28.1)-(28.13)
# ([Topic 28](../../../docs/topics/topic-28-time-course-longitudinal-and-survival-data.md))
# **Assumes:** `14`, `13`.
# **Reading order:** step 34 of 74, about 150 minutes.
#
# **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 14 each patient was measured several times, and a
# [mixed model](../../../docs/terms/mixed-model.md) gave every patient their own line. In Module 15 some values were
# only known to be "below the limit". This module needs both ideas.
#
# Time enters biology in two ways. We can follow a **value** over time: blood
# pressure at five visits. Or we can wait for an **event**: relapse, death, a
# machine that fails. Part A is short and finishes the first story. Part B is about
# the second. Its difficulty is that the study ends before every
# event has happened.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | do two groups drift apart? eqs. (28.1)-(28.2) | `y ~ treated * time` with random slopes |
# | differences between people are not changes within a person, eq. (28.3) | `groupby().transform("mean")` |
# | unfinished waiting times: [censoring](../../../docs/terms/censoring.md) | |
# | the [Kaplan-Meier curve](../../../docs/terms/kaplan-meier-curve.md), built by hand, eqs. (28.4)-(28.7) | a `for` loop, then `lifelines` |
# | comparing two curves: the [log-rank test](../../../docs/terms/log-rank-test.md), eq. (28.8) | |
# | the Cox model and the [hazard ratio](../../../docs/terms/hazard-and-hazard-ratio.md), eqs. (28.9)-(28.10) | `lifelines.CoxPHFitter` |
# | when one hazard ratio is not enough, eqs. (28.11)-(28.12) | |
# | two kinds of event: [competing risks](../../../docs/terms/competing-risks.md), eq. (28.13) | |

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
from scipy import stats                  # scipy: normal and chi-squared distributions
import statsmodels.formula.api as smf    # statsmodels: mixed models and regression from a formula
import lifelines                         # lifelines: survival analysis
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("28a_survival_and_longitudinal")
rng = np.random.default_rng(28)

# %% [markdown]
# # Part A: a value that changes over time
#
# ## 1. Do the two groups drift apart?
#
# Thirty patients lose lung function. Half of them get a drug that should slow
# the loss. Each patient is measured at five yearly visits. The model gives every
# patient their own start and their own slope (eqs. (28.1)-(28.2)):
#
# $$y_{ij} = \beta_0 + b_{0i} + \gamma A_i + (\beta_1 + \delta A_i + b_{1i})\,t_{ij} + \varepsilon_{ij}, \qquad (b_{0i}, b_{1i}) \sim \mathcal N(\mathbf 0, \boldsymbol\Sigma)$$
#
# where $y_{ij}$ is the value of patient $i$ at visit $j$, $t_{ij}$ the time in
# years, and $A_i$ is 1 for treated patients and 0 for the others. $\beta_0$ and $\beta_1$ are
# the average start and slope of the untreated. $b_{0i}$ and $b_{1i}$ are how far patient $i$
# is from the average, with [covariance](../../../docs/terms/covariance.md) matrix $\boldsymbol\Sigma$, and
# $\varepsilon_{ij}$ is the noise of one measurement.
#
# Two numbers describe the drug. $\gamma$ is the difference at time 0. It should be
# zero, because nobody has taken the drug yet. $\delta$ is the difference in **slope**: how much less a treated
# patient loses each year. That is the question. It is the *[interaction](../../../docs/terms/interaction.md)* of
# treatment and time (Module 12). In the simulation $\delta = 0.4$.

# %%
n_patients = 30
n_visits = 5
visits = pd.DataFrame({"patient": np.repeat(np.arange(n_patients), n_visits), "time": np.tile(np.arange(n_visits), n_patients)})
visits["treated"] = (visits["patient"] >= 15).astype(int)
own_start = rng.normal(0, 1, n_patients)[visits["patient"]]
own_slope = rng.normal(0, 0.3, n_patients)[visits["patient"]]
visits["y"] = (10 + own_start + (-0.8 + 0.4 * visits["treated"] + own_slope) * visits["time"] + rng.normal(0, 0.5, len(visits)))

fit = smf.mixedlm("y ~ treated * time", visits, groups=visits["patient"], re_formula="~time").fit()
rows = ["treated", "time", "treated:time"]
course.show_table(pd.DataFrame({"estimate": fit.params[rows], "standard error": fit.bse[rows], "truth": [0, -0.8, 0.4]}), digits=2)

fig, ax = plt.subplots(figsize=(7, 4.2))
for treated, colour, label in [(0, "blue", "control"), (1, "red", "treated")]:
    group = visits[visits["treated"] == treated]
    for _, one in group.groupby("patient"):
        ax.plot(one["time"], one["y"], color=plots.PALETTE[colour], alpha=0.25, lw=1)
    ax.plot(group.groupby("time")["y"].mean(), color=plots.PALETTE[colour], lw=3.5, label=label)
ax.set_xticks(range(n_visits))
ax.set_xlabel("years since the start")
ax.set_ylabel("lung function")
ax.set_title("Thin: one patient. Thick: the average of the group")
ax.legend()
course.show(fig, "drift_apart")

# %% [markdown]
# **What you see.** The thick lines start close together and then drift apart.
# The row `treated:time` is this growing gap, per year. Its estimate is within
# two [standard errors](../../../docs/terms/standard-error.md) of 0.4. The row `treated` is the gap at the start, and it is
# small compared with its standard error.
#
# A common mistake is to read `treated` as "the effect of the treatment". In this
# model it is only the difference at time 0.

# %% [markdown]
# ## 2. People who differ, and a person who changes
#
# Forty people count their steps and rate their tiredness on six days. Active
# people are less tired in general. But on a day with more steps than usual,
# the same person is *more* tired. So the question "do steps make you tired?" has two
# answers, with opposite signs. We separate them by splitting the steps into two
# parts (eq. (28.3)):
#
# $$y_{ij} = \beta_0 + \beta_B\,\bar x_i + \beta_W\,(x_{ij} - \bar x_i) + \varepsilon_{ij}$$
#
# where $x_{ij}$ is the number of steps (in thousands) of person $i$ on day $j$,
# $\bar x_i$ the average of this person, $\beta_B$ the effect *between* people
# and $\beta_W$ the effect *within* a person.

# %%
n_people = 40
usual = rng.normal(8, 2, n_people)                           # thousand steps on a usual day
days = pd.DataFrame({"person": np.repeat(np.arange(n_people), 6)})
extra = rng.normal(0, 0.7, len(days))
days["steps"] = usual[days["person"]] + extra
days["tired"] = 50 - 2 * usual[days["person"]] + 1 * extra + rng.normal(0, 0.4, len(days))

days["mean_steps"] = days.groupby("person")["steps"].transform("mean")      # the person's average, on each of their rows
days["deviation"] = days["steps"] - days["mean_steps"]
pooled = smf.ols("tired ~ steps", days).fit()
split = smf.ols("tired ~ mean_steps + deviation", days).fit()
course.show_table(pd.DataFrame({"estimate": [pooled.params["steps"], split.params["mean_steps"], split.params["deviation"]],
                                "truth": ["(a mixture)", "-2", "1"]}, index=["all days in one regression", "between people", "within a person"]), digits=2)

fig, ax = plt.subplots(figsize=(7, 4.2))
for person, colour in zip(range(9), plt.get_cmap("tab10").colors):
    one = days[days["person"] == person]
    line = stats.linregress(one["steps"], one["tired"])
    ends = np.array([one["steps"].min(), one["steps"].max()])
    ax.scatter(one["steps"], one["tired"], s=14, color=colour)
    ax.plot(ends, line.intercept + line.slope * ends, color=colour, lw=2)
ends = np.array([4, 12])
ax.plot(ends, split.params["Intercept"] + split.params["mean_steps"] * ends, color="black", ls="--", label="between people")
ax.set_xlabel("steps (thousands)")
ax.set_ylabel("tiredness")
ax.set_title("Nine people, six days each")
ax.legend()
course.show(fig, "between_within")

# %% [markdown]
# **What you see.** Each short coloured line goes up: more steps, more tired. The
# dashed line through the people goes down. One regression on all days reports
# a mixture that lies near the between-people value and hides the other one.
#
# (The regression ignores that six days come from one person. That is fine for the
# two estimates, but not for their standard errors: use a mixed model for those.)
#
# Curran and Bauer (2011) review this problem and note that studies often have the
# data to separate the two effects but do not do it. It matters for
# biomarkers of ageing: comparing young with old people is a "between"
# question, and following people while they age is a "within" question.

# %% [markdown]
# # Part B: waiting for an event
#
# ## 3. Stories without an end
#
# Two hundred patients enter a study after an operation. We want to know how long
# they stay free of relapse. Some relapse while we watch. Others are
# still well when the study ends, or move to another city. For them we know only
# that the relapse did **not** happen up to the last contact. This is
# **right-censoring**.
#
# Each patient $i$ gives two numbers:
#
# $$\tilde T_i = \min(T_i, C_i), \qquad \delta_i = \begin{cases}1 & \text{if } T_i \le C_i \text{ (relapse seen)}\\ 0 & \text{otherwise (censored)}\end{cases}$$
#
# where $T_i$ is the time to relapse, $C_i$ the time at which we lose sight of the
# patient, and $\tilde T_i$ the time we write down.
#
# In the simulation half of the patients relapse within 5 years. So the truth
# for "still well after 5 years" is 0.5. What do three quick calculations give?

# %%
n = 200
relapse_time = rng.exponential(5 / np.log(2), n)             # half of them within 5 years
last_contact = rng.uniform(0, 10, n)
time = np.minimum(relapse_time, last_contact)
seen = relapse_time <= last_contact                          # True: relapse seen; False: censored

shortcuts = {"use only patients with a relapse": np.mean(time[seen] > 5),
             "treat the last contact as a relapse": np.mean(time > 5),
             "count everybody without a seen relapse as well": 1 - np.mean((time <= 5) & seen)}
course.show_table(pd.DataFrame({"still well after 5 years": shortcuts} ).assign(truth=0.5), digits=2)

fig, ax = plt.subplots(figsize=(8, 4.2))
first = np.argsort(time[:14])
for row, i in enumerate(first):
    ax.plot([0, time[i]], [row, row], color=plots.PALETTE["blue"], lw=2)
    ax.plot(time[i], row, marker="x" if seen[i] else "o", color=plots.PALETTE["red"] if seen[i] else "black",
            markerfacecolor="white", ms=8, mew=2)
ax.plot([], [], "x", color=plots.PALETTE["red"], mew=2, label="relapse")
ax.plot([], [], "o", color="black", markerfacecolor="white", mew=2, label="censored: still well when last seen")
ax.set_yticks([])
ax.set_xlabel("years since the operation")
ax.set_ylabel("14 of the 200 patients")
ax.set_title("Some stories end with an event, others just stop")
ax.legend(loc="lower right")
course.show(fig, "unfinished_stories")

# %% [markdown]
# **What you see.** All three shortcuts are far from 0.5. The first keeps only
# the patients who relapsed soon enough to be seen. The second turns every lost
# patient into a relapse. The third makes a lost patient well for ever.
#
# We need a method that uses a censored patient for as long as we watched them, and
# not a day longer.

# %% [markdown]
# ## 4. The Kaplan-Meier curve
#
# The trick is to go through time step by step. To be well after 5 years, a
# patient must get past every single relapse date before that. At each date we ask only the
# patients who are **still being watched**: what share of them gets past it?
# Then we multiply the shares (eqs. (28.4) and (28.6)):
#
# $$S(t) = \Pr(T > t), \qquad \hat S(t) = \prod_{t_k \le t}\left(1 - \frac{d_k}{n_k}\right)$$
#
# where $S(t)$ is the **survival function**, the chance to be event-free at
# time $t$. The $t_k$ are the times at which an event was seen, $d_k$ is the number of
# events at $t_k$, and $n_k$ the number of patients **at risk**: neither relapsed
# nor lost before $t_k$. The sign $\prod$ means "multiply all of these".
#
# Eight patients are enough to do it by hand. A plus sign means censored:
# 1, 2+, 3, 3, 4+, 6, 7+, 8+.

# %%
small_time = np.array([1, 2, 3, 3, 4, 6, 7, 8])
small_seen = np.array([True, False, True, True, False, True, False, False])

survival = 1.0
rows = []
for t in np.unique(small_time[small_seen]):
    at_risk = np.sum(small_time >= t)
    events = np.sum((small_time == t) & small_seen)
    survival = survival * (1 - events / at_risk)
    rows.append({"time": t, "at risk": at_risk, "events": events, "share that gets past": 1 - events / at_risk, "S(t)": survival})
course.show_table(pd.DataFrame(rows).set_index("time"), digits=3)

# %% [markdown]
# **What you see.** At time 1 all eight are at risk and one relapses. At time 3 only six are
# left: one has relapsed, and the patient "2+" is gone. This patient helped at time 1 and is not
# counted afterwards. The curve goes down only when an event is seen.
#
# How sure are we? **Greenwood's formula** gives the [variance](../../../docs/terms/variance.md) (eq. (28.7)):
#
# $$\widehat{\operatorname{Var}}\big(\hat S(t)\big) = \hat S(t)^2\sum_{t_k \le t}\frac{d_k}{n_k(n_k - d_k)}$$
#
# Few patients at risk (small $n_k$) make the terms large. The interval
# $\hat S \pm 1.96\,\mathrm{SE}$ can leave the range from 0 to 1. So we compute it for
# $\log(-\log \hat S)$, which has no limits, and transform back:
#
# $$\hat S(t)^{\exp(\pm 1.96\,s)}, \qquad s = \frac{\mathrm{SE}(\hat S(t))}{\hat S(t)\,|\log \hat S(t)|}$$

# %%
# Saved in the course library as biostat/survival.py
def kaplan_meier(time, seen):
    """The Kaplan-Meier curve with Greenwood's standard error and 95% limits.

    time: the time of the event or of the last contact. seen: True if the event was seen.
    Returns one row per time with an event: time, at_risk, events, survival, se, lower, upper."""
    time, seen = np.asarray(time, float), np.asarray(seen, bool)
    event_times = np.unique(time[seen])
    at_risk = np.array([np.sum(time >= t) for t in event_times])
    events = np.array([np.sum(time[seen] == t) for t in event_times])
    survival = np.cumprod(1 - events / at_risk)
    with np.errstate(divide="ignore", invalid="ignore"):              # the last step can reach 0
        se = survival * np.sqrt(np.cumsum(events / (at_risk * (at_risk - events))))
        spread = np.exp(1.96 * se / (survival * np.abs(np.log(survival))))
    return pd.DataFrame({"time": event_times, "at_risk": at_risk, "events": events, "survival": survival, "se": se,
                         "lower": survival ** spread, "upper": survival ** (1 / spread)})


def survival_at(curve, t):
    """Read a Kaplan-Meier curve at time t."""
    before = curve.loc[curve["time"] <= t, "survival"]
    return before.iloc[-1] if len(before) else 1.0


# %% [markdown]
# Now the 200 patients of section 3, with the package `lifelines` as a check.
# Under the plot we write how many patients are still at risk.

# %%
from biostat import survival

curve = survival.kaplan_meier(time, seen)
reference = lifelines.KaplanMeierFitter().fit(time, seen)
course.check(survival.survival_at(curve, 5), float(reference.predict(5)), what="S(5)")
their_lower = reference.confidence_interval_.iloc[:, 0].loc[curve["time"]].to_numpy()
course.check(np.abs(curve["lower"].to_numpy() - their_lower).max(), 0, tol=1e-3, what="the largest difference in the lower limits")
print(f"still well after 5 years: {survival.survival_at(curve, 5):.2f} (truth 0.50)")

fig, ax = plt.subplots(figsize=(7.5, 4.6))
last = curve.iloc[-1]
ax.step(np.r_[0, curve["time"], time.max()], np.r_[1, curve["survival"], last["survival"]], where="post", color=plots.PALETTE["blue"], label="Kaplan-Meier")
ax.fill_between(np.r_[curve["time"], time.max()], np.r_[curve["lower"], last["lower"]], np.r_[curve["upper"], last["upper"]], step="post", color=plots.PALETTE["blue"], alpha=0.2, label="95% limits")
lost = time[~seen]
ax.plot(lost, [survival.survival_at(curve, t) for t in lost], "|", color="black", ms=8, label="censored")
grid = np.linspace(0, 10, 100)
ax.plot(grid, 0.5 ** (grid / 5), color=plots.PALETTE["red"], ls="--", label="truth")
for t in range(0, 11, 2):
    ax.text(t, -0.24, f"{np.sum(time >= t)}", ha="center", transform=ax.get_xaxis_transform())
ax.text(-0.5, -0.24, "at risk:", ha="right", transform=ax.get_xaxis_transform())
ax.set_ylim(0, 1.02)
ax.set_xlabel("years since the operation")
ax.set_ylabel("share still well, S(t)")
ax.legend()
course.show(fig, "kaplan_meier")

# %% [markdown]
# **What you see.** The curve follows the truth, although a large part of the
# patients is censored. On the right the band gets wide. Only a few patients are
# left there, and one relapse more or less would move the curve a lot. After the
# last relapse the curve stays flat. That does not mean that nobody relapses any
# more, only that nobody was watched long enough to see it.
#
# Do not trust the right end of such a curve by its look. Pocock et al. (2002)
# found many published survival plots that mislead. They recommend to show the extent of follow-up
# and the uncertainty, and to be careful about the shape of the curve.

# %% [markdown]
# ## 5. The assumption: losing sight must not depend on the risk
#
# Kaplan-Meier lets the watched patients speak for the lost ones. That is right if
# the lost patients would have done as well as the others. Leung et al. (1997) point out that in most
# observational studies the reason for censoring is unknown, so this has to be
# assumed.
#
# What if patients stop coming *because* they feel worse? We simulate 5,000 patients,
# so that chance plays no role. Half of them are frail and
# relapse four times as fast. In the first study patients leave at random. In the
# second, the frail patients leave much earlier than the others.

# %%
n = 5000
frail = rng.random(n) < 0.5
relapse_time = rng.exponential(1 / np.where(frail, 0.4, 0.1))
leave = {"leaving at random": rng.exponential(1 / np.full(n, 0.25)),
         "the frail leave early": rng.exponential(1 / np.where(frail, 0.6, 0.05))}

fig, ax = plt.subplots(figsize=(7, 4.2))
grid = np.linspace(0, 8, 100)
truth = 0.5 * np.exp(-0.4 * grid) + 0.5 * np.exp(-0.1 * grid)
ax.plot(grid, truth, color="black", ls="--", label="truth")
print(f"still well after 5 years: truth {0.5 * np.exp(-2) + 0.5 * np.exp(-0.5):.2f}")
for (name, left), colour in zip(leave.items(), ["blue", "red"]):
    curve_here = survival.kaplan_meier(np.minimum(relapse_time, left), relapse_time <= left)
    inside = curve_here["time"] <= 8
    ax.step(curve_here["time"][inside], curve_here["survival"][inside], where="post", color=plots.PALETTE[colour], label=name)
    print(f"  {name}: Kaplan-Meier {survival.survival_at(curve_here, 5):.2f}, censored {np.mean(relapse_time > left):.0%}")
ax.set_ylim(0, 1)
ax.set_xlabel("years")
ax.set_ylabel("share still well")
ax.legend()
course.show(fig, "leaving_for_a_reason")

# %% [markdown]
# **What you see.** In both studies about half of the patients are censored.
# With random leaving the curve is right. When the frail leave
# early, the curve is too high: the healthy ones remain and speak for all.
# Nothing in the data shows the error. You have to ask *why* patients left.

# %% [markdown]
# ## 6. Two curves: the log-rank test
#
# Now a trial: 200 patients get a new drug, 200 do not. The drug halves the rate
# of relapse. Are two curves different by more than chance?
#
# We go again from event to event. Suppose the drug does nothing. When a relapse
# happens and 40 of the 100 patients at risk are treated, the chance that it hits
# a treated patient is 40/100. So we expect 0.4 relapses among the treated. We add up what we expect and what
# we see (eq. (28.8)):
#
# $$Z = \frac{\sum_k (d_{1k} - E_{1k})}{\sqrt{\sum_k V_k}}, \qquad E_{1k} = d_k\frac{n_{1k}}{n_k}, \qquad V_k = \frac{d_k (n_k - d_k)\, n_{1k}\, n_{0k}}{n_k^2 (n_k - 1)}$$
#
# where, at event time $t_k$, $d_{1k}$ is the number of events among the treated and $E_{1k}$ the
# number expected. $n_{1k}$ and $n_{0k}$ are the treated and untreated patients at
# risk, $n_k = n_{1k} + n_{0k}$, and $V_k$ is the variance (from the [hypergeometric](../../../docs/terms/hypergeometric-distribution.md) distribution, the same
# one as in Fisher's test, Module 07). If the drug does nothing, $Z$ is close to a standard
# normal variable.

# %%
# Saved in the course library as biostat/survival.py
def log_rank(time, seen, group):
    """Log-rank test of group 1 against group 0. Returns observed, expected, z and p for group 1."""
    time, seen, group = np.asarray(time, float), np.asarray(seen, bool), np.asarray(group)
    observed = expected = variance = 0.0
    for t in np.unique(time[seen]):
        n_all = np.sum(time >= t)
        n_1 = np.sum((time >= t) & (group == 1))
        d_all = np.sum((time == t) & seen)
        observed += np.sum((time == t) & seen & (group == 1))
        expected += d_all * n_1 / n_all
        if n_all > 1:
            variance += d_all * (n_all - d_all) * n_1 * (n_all - n_1) / (n_all**2 * (n_all - 1))
    z = (observed - expected) / np.sqrt(variance)
    return {"observed": observed, "expected": expected, "z": z, "p": 2 * stats.norm.sf(abs(z))}


# %%
from biostat import survival

drug = np.repeat([0, 1], 200)
relapse_time = rng.exponential(5 / np.log(2) / np.where(drug == 1, 0.5, 1.0))
last_contact = rng.uniform(0, 12, 400)
time = np.minimum(relapse_time, last_contact)
seen = relapse_time <= last_contact

test = survival.log_rank(time, seen, drug)
reference = lifelines.statistics.logrank_test(time[drug == 1], time[drug == 0], seen[drug == 1], seen[drug == 0])
course.check(test["p"], reference.p_value, what="the log-rank p-value")
print(f"relapses among the treated: seen {test['observed']:.0f}, expected without an effect {test['expected']:.1f};  z = {test['z']:.2f}, p = {test['p']:.1g}")

fig, ax = plt.subplots(figsize=(7, 4.2))
for g, colour, label in [(0, "red", "control"), (1, "blue", "drug")]:
    one = survival.kaplan_meier(time[drug == g], seen[drug == g])
    ax.step(np.r_[0, one["time"]], np.r_[1, one["survival"]], where="post", color=plots.PALETTE[colour], label=label)
    ax.fill_between(one["time"], one["lower"], one["upper"], step="post", color=plots.PALETTE[colour], alpha=0.12)
ax.set_ylim(0, 1.02)
ax.set_xlabel("years")
ax.set_ylabel("share still well")
ax.legend()
course.show(fig, "two_curves")

# %% [markdown]
# **What you see.** The treated patients have clearly fewer relapses than we
# would expect if the drug did nothing, and the [p-value](../../../docs/terms/p-value.md) is small. The test uses the whole curves, not one chosen
# year.

# %% [markdown]
# ## 7. How large is the effect? The Cox model
#
# A p-value does not say how much the drug helps. For this we need the **hazard**:
# the rate of events at time $t$ among those who are still event-free (eqs. (28.4)-(28.5)):
#
# $$h(t) = \lim_{\Delta \to 0}\frac{\Pr(t \le T < t + \Delta \mid T \ge t)}{\Delta}, \qquad S(t) = \exp\left(-\int_0^t h(u)\,du\right)$$
#
# where $\Delta$ is a short piece of time. A hazard of 0.14 per year means: of 100 patients who are well
# today, about 1.2 relapse in the next month. The **Cox model** says that the drug multiplies the
# hazard by a constant (eq. (28.9)):
#
# $$h(t \mid A) = h_0(t)\,e^{\beta A}$$
#
# where $A$ is 1 with the drug and 0 without, $h_0(t)$ is the hazard without the
# drug, and $e^\beta$ is the **hazard ratio**.
#
# Cox's idea was to estimate $\beta$ without knowing $h_0(t)$ at all. Again we look at
# one relapse at a time and ask: *given* that somebody relapses now, how likely is it that it is
# this patient? (eq. (28.10))
#
# $$L(\beta) = \prod_{\text{relapses } i}\frac{e^{\beta A_i}}{\sum_{j \text{ at risk}} e^{\beta A_j}}$$
#
# The unknown $h_0(t)$ is in the numerator and in the denominator, and
# cancels. We compute $\log L$ for many hazard ratios and take the best.

# %%
def log_partial_likelihood(beta):
    weight = np.exp(beta * drug)
    return sum(beta * drug[i] - np.log(weight[time >= time[i]].sum()) for i in np.flatnonzero(seen))

ratios = np.exp(np.linspace(np.log(0.2), np.log(1.5), 400))
heights = np.array([log_partial_likelihood(np.log(ratio)) for ratio in ratios])
best = ratios[heights.argmax()]
inside = ratios[heights > heights.max() - 1.92]              # Module 04: these hazard ratios fit almost as well

cox = lifelines.CoxPHFitter().fit(pd.DataFrame({"time": time, "seen": seen, "drug": drug}), "time", "seen")
low, high = np.exp(cox.confidence_intervals_.loc["drug"])
print(f"by hand:   hazard ratio {best:.2f}, 95% interval {inside.min():.2f} to {inside.max():.2f}")
print(f"lifelines: hazard ratio {np.exp(cox.params_['drug']):.2f}, 95% interval {low:.2f} to {high:.2f}")

fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(ratios, heights, color=plots.PALETTE["blue"])
ax.axvline(best, color=plots.PALETTE["red"], label=f"best: {best:.2f}")
ax.axvspan(inside.min(), inside.max(), color=plots.PALETTE["blue"], alpha=0.12, label="95% interval")
ax.axvline(1, color="black", ls="--", label="no effect")
ax.set_xlabel("hazard ratio")
ax.set_ylabel("log partial likelihood")
ax.legend()
course.show(fig, "partial_likelihood")

# %% [markdown]
# **What you see.** The curve has one top, and the package finds the same place. The true
# value 0.5 lies inside the interval, which is wide.
#
# A hazard ratio of 0.5 means: at every moment, a treated patient who is still well has
# half the *rate* of relapse. It does **not** mean twice as many years, and not half as
# many relapses in the end.

# %% [markdown]
# ### Example 1: Why events count, not patients
#
# **Goal.** See how far a hazard ratio from one study can be from the truth, and
# what decides this. If the hazard is constant, it is simply events divided by
# years of watching. So we can simulate thousands of studies quickly.

# %%
def one_study(n_per_group, study_years):
    """Hazard ratio (from events per year of watching) and number of events."""
    group = np.repeat([0, 1], n_per_group)
    relapse = rng.exponential(5 / np.log(2) / np.where(group == 1, 0.5, 1.0))
    watched = np.minimum(relapse, study_years)
    event = relapse <= study_years
    rate = [event[group == g].sum() / watched[group == g].sum() for g in (0, 1)]
    return rate[1] / rate[0], event.sum()

settings = {"100 per group, 6 years": (100, 6), "500 per group, 1 year": (500, 1), "500 per group, 6 years": (500, 6)}
rows = {}
for name, setting in settings.items():
    ratio, events = np.array([one_study(*setting) for _ in range(1000)]).T
    rows[name] = {"events": events.mean(), "95% of studies from": np.quantile(ratio, 0.025), "to": np.quantile(ratio, 0.975),
                  "SD of log ratio": np.log(ratio).std(), "2 / sqrt(events)": 2 / np.sqrt(events.mean())}
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** The first two studies have about the same number of
# events and are about equally unsure, although the second has five times as many
# patients. The third study has many more events and is much more precise.
#
# **Why.** Only an event tells us which group was hit. With two groups of equal size
# the standard error of the log hazard ratio is about $2/\sqrt d$, where $d$ is
# the number of events (Schoenfeld 1983). To make a trial more precise, include
# more patients *or* watch longer.
#
# You may also hear "at least 10 events for every variable in the model".
# Vittinghoff and McCulloch (2007) tested this rule by simulation and found it
# often too strict. Treat it as a warning, not a law.

# %% [markdown]
# ## 8. When one hazard ratio is not enough
#
# The Cox model assumes that the hazard ratio is the same on every day (**proportional
# hazards**). Some treatments need time to work. Xu et al. (2017) describe this for
# cancer vaccines: the curves run together at first and separate later. A log-rank
# test that ignores this loses [power](../../../docs/terms/power.md).
#
# We simulate a drug that does nothing for two years and then cuts the hazard to 0.4 of
# its value. The same trial is analysed after 2, 4, 6 and 10 years. We
# also compute the average time without relapse up to year $\tau$, the **restricted mean survival time** (eq. (28.12)):
#
# $$\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$$
#
# This is the area under the survival curve up to a chosen time $\tau$. It
# needs no assumption about hazards, and it is measured in years.

# %%
# Saved in the course library as biostat/survival.py
def restricted_mean(time, seen, horizon):
    """Average event-free time up to `horizon`: the area under the Kaplan-Meier curve."""
    curve = kaplan_meier(time, seen)
    curve = curve[curve["time"] < horizon]
    borders = np.r_[0, curve["time"], horizon]
    heights = np.r_[1, curve["survival"]]
    return np.sum(np.diff(borders) * heights)


# %%
from biostat import survival

n = 2000
drug = np.repeat([0, 1], n // 2)
relapse_time = rng.exponential(1 / 0.2, n)                                     # without the drug: 0.2 per year
late = (drug == 1) & (relapse_time > 2)
relapse_time[late] = 2 + (relapse_time[late] - 2) / 0.4                        # after year 2 the clock runs slower

rows = {}
for years in [2, 4, 6, 10]:
    time, seen = np.minimum(relapse_time, years), relapse_time <= years
    cox = lifelines.CoxPHFitter().fit(pd.DataFrame({"time": time, "seen": seen, "drug": drug}), "time", "seen")
    rows[f"study of {years} years"] = {"hazard ratio": np.exp(cox.params_["drug"]),
                                       "years gained (RMST)": np.subtract(*[survival.restricted_mean(time[drug == g], seen[drug == g], years) for g in (1, 0)])}
course.show_table(pd.DataFrame(rows).T, digits=2)

fig, ax = plt.subplots(figsize=(7, 4.2))
curves = {}
for g, colour, label in [(0, "red", "control"), (1, "blue", "drug")]:
    one = survival.kaplan_meier(time[drug == g], seen[drug == g])
    curves[g] = [survival.survival_at(one, t) for t in np.linspace(0, 10, 300)]
    ax.plot(np.linspace(0, 10, 300), curves[g], color=plots.PALETTE[colour], label=label)
ax.fill_between(np.linspace(0, 10, 300), curves[0], curves[1], color="grey", alpha=0.25, label="years gained, up to year 10")
ax.axvline(2, color="black", ls=":")
ax.text(2.1, 0.05, "the drug starts to work")
ax.set_ylim(0, 1.02)
ax.set_xlabel("years")
ax.set_ylabel("share still well")
ax.legend()
course.show(fig, "late_effect")

# %% [markdown]
# **What you see.** One drug, the same patients, four different hazard
# ratios. The study of two years finds nothing. Later the hazard ratio falls, because more
# and more of the "working" years enter the average. No row shows the values we
# put in, which were 1 and then 0.4.
#
# This happens in real trials. Hernan (2010) discusses the Women's Health
# Initiative. The hazard ratio of heart disease with hormone therapy was reported as 1.24. But
# it was 1.81 in the first year and 0.70 after the fifth.
#
# What to do?
#
# - Always show the survival curves.
# - Give a difference that can be read on them: the share without an event at a chosen
#   time, or the years gained up to $\tau$. Royston and Parmar (2013) and Uno et al. (2014)
#   recommend such measures when the hazard ratio is not constant.
# - Choose $\tau$ before you see the data, and report it.
#
# There are tests for proportional hazards (eq. (28.11), used in Module 28b). Stensrud and
# Hernan (2020) argue against relying on them: the ratio is hardly ever
# exactly constant, so a large p-value mostly means that the study was too small to
# see it.

# %% [markdown]
# ### Example 2: A harmful drug that seems to protect later
#
# **Goal.** In that trial the hazard ratio fell below 1 after five years. Did the
# therapy become protective? Suppose 1 in 5 women is susceptible, with a hazard of 0.3 per
# year. The others have 0.005. The therapy multiplies *every* woman's hazard by 1.8, on
# every day. Which hazard ratio does the study see in each year?

# %%
def share_well(t, factor):
    """Share of women without the disease at time t (no chance involved)."""
    return 0.2 * np.exp(-0.3 * factor * t) + 0.8 * np.exp(-0.005 * factor * t)

def risk_in_year(year, factor):
    """Share that falls ill during the year, among those who were well when it began."""
    return 1 - share_well(year, factor) / share_well(year - 1, factor)

years = np.arange(1, 11)
seen_ratio = np.array([np.log(1 - risk_in_year(y, 1.8)) / np.log(1 - risk_in_year(y, 1.0)) for y in years])    # average hazards of the year
print("hazard ratio seen in years 1 to 10:", seen_ratio.round(2))
print(f"well after 10 years: {share_well(10, 1.8):.3f} with therapy, {share_well(10, 1.0):.3f} without")

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.plot(years, seen_ratio, "o-", color=plots.PALETTE["blue"], label="what the study sees")
ax.axhline(1.8, color=plots.PALETTE["red"], label="what happens to every woman")
ax.axhline(1, color="black", ls="--")
ax.set_xlabel("year of the study")
ax.set_ylabel("hazard ratio in this year")
ax.legend()
course.show(fig, "built_in_selection")

# %% [markdown]
# **What you see.** The hazard ratio starts at 1.65, falls, and is below 1 from year 5 to
# year 9. Yet the therapy harms every woman on every day, and at year 10 fewer treated women are well.
#
# **Why.** The therapy makes the susceptible women ill sooner. After some
# years few of them are left in the therapy group, and more are left in the other one. The groups were
# equal at the start, but those who are *still well* are no longer equal. (In year 10
# the ratio rises again: by then few susceptible women are left in either group.) Hernan (2010) calls
# this the built-in [selection bias](../../../docs/terms/selection-bias-and-immortal-time.md) of the hazard ratio. We chose the numbers here, so
# this shows that it *can* explain the trial, not that it does.

# %% [markdown]
# ## 9. Two kinds of event: competing risks
#
# Older patients can die of something else before they relapse. After that a relapse is
# impossible. This is a **competing risk**. It is tempting to treat
# these deaths as censored and to report $1 - \hat S$ as the chance of relapse. But a
# censored patient is one who *could still* relapse. The dead cannot.
#
# The correct quantity is the **cumulative incidence** (eq. (28.13)):
#
# $$\mathrm{CIF}(t) = \sum_{t_k \le t}\hat S_{\text{any}}(t_{k-1})\,\frac{r_k}{n_k}$$
#
# where $\hat S_{\text{any}}(t_{k-1})$ is the share of patients who had *neither* event before $t_k$, $r_k$
# is the number of relapses at $t_k$, and $n_k$ the number at risk. In words: to relapse now, you must
# first have got here alive and well.

# %%
# Saved in the course library as biostat/survival.py
def cumulative_incidence(time, kind, which=1):
    """Chance of an event of type `which` over time, when other types can prevent it.

    kind: 0 for censored, 1, 2, ... for the type of event."""
    time, kind = np.asarray(time, float), np.asarray(kind)
    any_event = kaplan_meier(time, kind > 0)
    free_before = np.r_[1, any_event["survival"].to_numpy()[:-1]]
    of_this_type = np.array([np.sum((time == t) & (kind == which)) for t in any_event["time"]])
    return pd.DataFrame({"time": any_event["time"], "incidence": np.cumsum(free_before * of_this_type / any_event["at_risk"])})


# %%
from biostat import survival

n = 2000
relapse_time = rng.exponential(1 / 0.10, n)
death_time = rng.exponential(1 / 0.15, n)
last_contact = rng.uniform(2, 14, n)
time = np.minimum(np.minimum(relapse_time, death_time), last_contact)
kind = np.where(time == last_contact, 0, np.where(time == relapse_time, 1, 2))       # 0 censored, 1 relapse, 2 death

as_censored = survival.kaplan_meier(time, kind == 1)
incidence = survival.cumulative_incidence(time, kind)
truth = np.mean((relapse_time <= 10) & (relapse_time < death_time))                  # everybody watched to the end
course.show_table(pd.DataFrame({"chance of a relapse within 10 years": [truth, 1 - survival.survival_at(as_censored, 10),
                                incidence.loc[incidence["time"] <= 10, "incidence"].iloc[-1]]},
                               index=["what happened to the 2,000", "1 - Kaplan-Meier, deaths as censored", "cumulative incidence"]), digits=2)

fig, ax = plt.subplots(figsize=(7, 4.2))
ax.step(as_censored["time"], 1 - as_censored["survival"], where="post", color=plots.PALETTE["red"], label="1 - Kaplan-Meier")
ax.step(incidence["time"], incidence["incidence"], where="post", color=plots.PALETTE["blue"], label="cumulative incidence")
ax.plot(10, truth, "o", color="black", ms=8, label="what really happened")
ax.set_xlim(0, 12)
ax.set_xlabel("years")
ax.set_ylabel("chance of a relapse")
ax.legend()
course.show(fig, "competing_risks")

# %% [markdown]
# **What you see.** Kaplan-Meier promises far more relapses than there are. It answers
# "how many would relapse if nobody could die?", which describes no real patient. The cumulative incidence matches what
# happened.
#
# Austin et al. (2016) state this as a rule: use the cumulative incidence function
# to estimate the chance of an event when there are competing risks. The error does not go
# away when the two kinds of event are independent, as they are here.

# %% [markdown]
# ## 10. What to do when
#
# | Question or situation | Use |
# |---|---|
# | Do groups change differently over time? | mixed model with random slopes; read treatment x time |
# | A predictor that varies between and within people | the person's mean and the deviation from it, both in the model |
# | What share is event-free at 5 years? | Kaplan-Meier with limits and numbers at risk |
# | Are two curves different? | log-rank test |
# | How large is the effect, with [covariates](../../../docs/terms/covariate.md)? | Cox model, with the interval, and the curves beside it |
# | The effect comes late, or the curves cross | difference at a chosen time, or RMST |
# | Another event makes yours impossible | cumulative incidence |
# | Patients left because they were worse | no method above repairs this; find out why they left |
# | Groups defined by something that happens *later* ("responders") | immortal time [bias](../../../docs/terms/bias.md), Module 28b |

# %% [markdown]
# ## What to take away
#
# 1. In a study over time the treatment effect is the difference in *change*.
# 2. A difference between people is not a change within a person.
# 3. A censored patient counts for as long as they were watched. Do not drop
#    them, and do not count them as an event.
# 4. Kaplan-Meier assumes that leaving has nothing to do with the risk.
# 5. The number of events decides how precise a survival study is.
# 6. A hazard ratio is an average over the years of the study. Show the curves too.
# 7. If another event can come first, use the cumulative incidence.
#
# ## Sources
#
# - Austin PC, Lee DS, Fine JP (2016). Introduction to the analysis of survival data in the presence of competing risks. *Circulation* 133(6):601-609. [doi](https://doi.org/10.1161/CIRCULATIONAHA.115.017719)
# - Curran PJ, Bauer DJ (2011). The disaggregation of within-person and between-person effects in longitudinal models of change. *Annual Review of Psychology* 62:583-619. [doi](https://doi.org/10.1146/annurev.psych.093008.100356)
# - Hernan MA (2010). The hazards of hazard ratios. *Epidemiology* 21(1):13-15. [doi](https://doi.org/10.1097/EDE.0b013e3181c1ea43)
# - Leung KM, Elashoff RM, Afifi AA (1997). Censoring issues in survival analysis. *Annual Review of Public Health* 18:83-104. [doi](https://doi.org/10.1146/annurev.publhealth.18.1.83)
# - Pocock SJ, Clayton TC, Altman DG (2002). Survival plots of time-to-event outcomes in clinical trials: good practice and pitfalls. *Lancet* 359:1686-1689. [doi](https://doi.org/10.1016/S0140-6736(02)08594-X)
# - Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. *BMC Medical Research Methodology* 13:152. [doi](https://doi.org/10.1186/1471-2288-13-152)
# - Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. *Biometrics* 39(2):499-503. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6354290/)
# - Stensrud MJ, Hernan MA (2020). Why test for proportional hazards? *JAMA* 323(14):1401-1402. [doi](https://doi.org/10.1001/jama.2020.1267)
# - Uno H, et al. (2014). Moving beyond the hazard ratio in quantifying the between-group difference in survival analysis. *Journal of Clinical Oncology* 32(22):2380-2385. [doi](https://doi.org/10.1200/JCO.2014.55.2208)
# - Vittinghoff E, McCulloch CE (2007). Relaxing the rule of ten events per variable in logistic and Cox regression. *American Journal of Epidemiology* 165(6):710-718. [doi](https://doi.org/10.1093/aje/kwk052)
# - Xu Z, Zhen B, Park Y, Zhu B (2017). Designing therapeutic cancer vaccine trials with delayed treatment effect. *Statistics in Medicine* 36(4):592-605. [doi](https://doi.org/10.1002/sim.7157)
#
# **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.ipynb).
