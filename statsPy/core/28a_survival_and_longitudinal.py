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
# **Reading order:** step 34 of 72, about 45 minutes.
#
# **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.ipynb).
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | repeated measures: the treatment x time [interaction](../../../docs/terms/interaction.md), eqs. (28.1)-(28.2) | [mixed models](../../../docs/terms/mixed-model.md) with random slopes |
# | between- vs within-person effects, eq. (28.3) | person means |
# | survival function, [hazard](../../../docs/terms/hazard-and-hazard-ratio.md), [censoring](../../../docs/terms/censoring.md), eqs. (28.4)-(28.5) | |
# | [Kaplan-Meier](../../../docs/terms/kaplan-meier-curve.md) and Greenwood's [variance](../../../docs/terms/variance.md) by hand, eqs. (28.6)-(28.7) | `lifelines.KaplanMeierFitter` |
# | [log-rank test](../../../docs/terms/log-rank-test.md) and Cox regression, eqs. (28.8)-(28.10) | `CoxPHFitter` |
# | RMST, eq. (28.12) | |
#
# **Where this fits.** Many outcomes unfold over time: repeated measurements
# on the same people, and times until an event. This module combines mixed
# models (14) and censoring (15) into longitudinal and survival analysis, used
# again in Applied 28b and 45.
#

# %% [markdown]
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show` and the checker
# `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib, warnings
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.formula.api as smf
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
warnings.filterwarnings("ignore")

OUT = setup("28a_survival_and_longitudinal")
rng = np.random.default_rng(28)

# %% [markdown]
# # Part A: longitudinal data
#

# %% [markdown]
# ## 1. The estimand is the treatment x time interaction
#
# With a [random intercept](../../../docs/terms/fixed-and-random-effects.md) and slope per subject (eqs. (28.1)-(28.2)):
#
# $$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})t_{ij} + \mathbf{x}_i^\top\boldsymbol\gamma + \varepsilon_{ij}, \qquad (b_{0i}, b_{1i}) \sim \mathcal{N}\big(\mathbf 0, \boldsymbol\Sigma_\tau\big)$$
#
# where $y_{ij}$ is subject $i$ at visit $j$, $t_{ij}$ the time, $b_{0i}, b_{1i}$
# subject deviations with [covariance](../../../docs/terms/covariance.md) matrix $\boldsymbol\Sigma_\tau$ (variances
# $\tau_0^2, \tau_1^2$). "Do the groups diverge over time?" is the
# treatment x time coefficient, not the treatment main effect.
#
# **What this cell does.** 30 subjects (15 treated), 5 visits; treated subjects
# decline more slowly (slope difference 0.4). Fits the mixed model and plots the
# trajectories. **Output:** coefficients and a figure.

# %%
S, T = 30, 5
subj = np.repeat(np.arange(S), T); time = np.tile(np.arange(T), S); trt = (subj >= 15).astype(int)
b0 = rng.normal(0, 1, S); b1 = rng.normal(0, 0.3, S)
lo = pd.DataFrame({"subj": subj, "time": time, "trt": trt})
lo["y"] = 10 + b0[subj] + (-0.5 + 0.4 * trt + b1[subj]) * time + rng.normal(0, 0.5, S * T)
fm = smf.mixedlm("y ~ trt * time", lo, groups=lo["subj"], re_formula="~time").fit()
show_table(pd.DataFrame({"estimate": fm.params[["trt", "time", "trt:time"]], "SE": fm.bse[["trt", "time", "trt:time"]]}))
fig, ax = plt.subplots()
for s in range(S):
    q = lo[lo.subj == s]; ax.plot(q.time, q.y, color=COLORS["red"] if s >= 15 else COLORS["blue"], alpha=0.35)
for g, c in [(0, "blue"), (1, "red")]:
    ax.plot(range(T), lo[lo.trt == g].groupby("time").y.mean(), color=COLORS[c], lw=3, label=["control", "treated"][g])
ax.set_xlabel("visit"); ax.set_ylabel("y"); ax.legend(); ax.set_title("The groups diverge: that is the interaction")
show(fig, "trajectories")

# %% [markdown]
# **What you see.** The interaction is the difference in slopes. The true value is
# 0.4 per visit, and the estimate lies within one or two SEs of it. The treatment
# main effect is the difference at baseline. Its true value is 0, and the
# estimate is small next to its SE.
#

# %% [markdown]
# ## 2. Between- versus within-person effects
#
# (eq. (28.3)): $y_{ij} = \beta_B\,\bar{t}_i + \beta_W\,(t_{ij}-\bar{t}_i) + \dots$,
# where $\bar t_i$ is person $i$'s average of a time-varying [covariate](../../../docs/terms/covariate.md) (such as
# age) and $\beta_W$ the within-person effect.
#
# **What this cell does.** A covariate whose within-person effect is -1 but whose
# between-person association is +2; fits the pooled slope and the decomposed
# model.

# %%
base = rng.normal(0, 2, 40); rows = []
for i in range(40):
    xi = base[i] + rng.normal(0, 0.5, 6); rows.append(pd.DataFrame({"id": i, "x": xi, "y": 2 * base[i] - 1 * (xi - base[i]) + rng.normal(0, 0.3, 6)}))
bw = pd.concat(rows); bw["xbar"] = bw.groupby("id").x.transform("mean"); bw["xdev"] = bw.x - bw.xbar
print(f"pooled slope: {smf.ols('y ~ x', bw).fit().params['x']:+.2f}")
f2 = smf.ols("y ~ xbar + xdev", bw).fit()
print(f"between-person beta_B: {f2.params['xbar']:+.2f};  within-person beta_W: {f2.params['xdev']:+.2f}")

# %% [markdown]
# **What you see.** The pooled slope is a blend dominated by the between-person
# association (+2); the within-person effect (-1), usually the biological
# question, has the opposite sign.
#
# # Part B: survival
#

# %% [markdown]
# **What this cell does.** Plots 8 of the 40 people, each in its own colour
# with its own within-person line, plus the line through the person means
# (between-person). **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 4))
pm = bw.groupby("id")[["x", "y"]].mean()
for i, col in zip(range(8), plt.get_cmap("tab10").colors):
    dd_ = bw[bw.id == i]; ax.scatter(dd_.x, dd_.y, s=12, color=col)
    b_ = np.polyfit(dd_.x, dd_.y, 1); xs = np.array([dd_.x.min(), dd_.x.max()]); ax.plot(xs, np.polyval(b_, xs), color=col)
bb = np.polyfit(pm.x, pm.y, 1); xs = np.array([pm.x.min(), pm.x.max()]); ax.plot(xs, np.polyval(bb, xs), "k--", lw=2, label="between people")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(fontsize=8); ax.set_title("Within each person y falls; across people it rises")
show(fig, "between_within")

# %% [markdown]
# **What you see.** The short coloured lines slope down (a within-person
# effect of $-1$) while the dashed line across people slopes up (+2). A pooled
# regression mixes the two; separating person means from deviations recovers
# both.
#

# %% [markdown]
# ## 3. Survival, hazard, censoring
#
# (eqs. (28.4)-(28.5)):
#
# $$S(t) = \Pr(T>t), \qquad h(t) = \lim_{\Delta\to0}\frac{\Pr(t\le T<t+\Delta \mid T\ge t)}{\Delta}, \qquad S(t) = \exp\big(-H(t)\big), \ H(t) = \int_0^t h(u)\,du$$
#
# where $T$ is the event time, $S$ the survival function, $h$ the hazard (event
# rate among those still at risk) and $H$ the cumulative hazard. With
# right-censoring we see $\tilde T = \min(T, C)$ and $\delta = 1$ if the event was
# observed.
#
# **What this cell does.** Simulates 200 patients with exponential event times
# (median 5 years) and [uniform](../../../docs/terms/uniform-distribution.md) censoring, and compares three wrong estimates of
# the 5-year survival with the Kaplan-Meier estimate. **Output:** a table.

# %%
Tev = rng.exponential(5 / np.log(2), 200); Ccen = rng.uniform(0, 10, 200)
obs_t = np.minimum(Tev, Ccen); event = (Tev <= Ccen).astype(int)
km = KaplanMeierFitter().fit(obs_t, event)
show_table(pd.DataFrame({"method": ["truth exp(-ln2)", "drop censored", "treat censoring as events", "ignore censoring (count survivors)", "Kaplan-Meier"],
                         "S(5)": [0.5, np.mean(obs_t[event == 1] > 5), np.mean(obs_t > 5), 1 - np.mean((obs_t <= 5) & (event == 1)),
                                  float(km.predict(5))]}))

# %% [markdown]
# **What you see.** Each shortcut is [biased](../../../docs/terms/bias.md); Kaplan-Meier is close to the true
# 0.5.
#

# %% [markdown]
# **What this cell does.** Draws the Kaplan-Meier curve and the true survival
# curve $S(t) = e^{-\ln 2\, t/5}$, and marks each method's estimate of $S(5)$.
# **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 4))
km.plot_survival_function(ax=ax, color=COLORS["blue"], ci_show=True)
tt_ = np.linspace(0, 10, 200); ax.plot(tt_, np.exp(-np.log(2) * tt_ / 5), "k--", label="truth")
for val, lab, col in [(np.mean(obs_t[event == 1] > 5), "drop censored", "red"), (np.mean(obs_t > 5), "censoring = event", "orange"),
                      (1 - np.mean((obs_t <= 5) & (event == 1)), "ignore censoring", "purple")]:
    ax.plot(5, val, "o", color=COLORS[col], ms=9, label=f"{lab}: {val:.2f}")
ax.set_xlabel("years"); ax.set_ylabel("survival probability"); ax.legend(fontsize=7); ax.set_title("Only Kaplan-Meier tracks the truth")
show(fig, "censor_methods")

# %% [markdown]
# **What you see.** The Kaplan-Meier curve follows the true curve; the three
# naive estimates of survival at 5 years land far from 0.5 in both directions,
# because each mishandles the people whose follow-up ended early.
#

# %% [markdown]
# ## 4. Kaplan-Meier and Greenwood by hand
#
# (eqs. (28.6)-(28.7)):
#
# $$\hat{S}(t) = \prod_{t_{(i)}\le t}\left(1 - \frac{d_i}{n_i}\right), \qquad \widehat{\operatorname{Var}}\big(\hat{S}(t)\big) = \hat{S}(t)^2 \sum_{t_{(i)}\le t}\frac{d_i}{n_i(n_i-d_i)}$$
#
# where $t_{(i)}$ are the distinct event times, $d_i$ the events and $n_i$ the
# number at risk at each.
#
# **What this cell does.** Implements both formulas, checks them against the
# library, and plots the curve with a 95% band. **Output:** a check and a figure.

# %%
def km_by_hand(t, e):
    times = np.sort(np.unique(t[e == 1])); S, v, out = 1.0, 0.0, []
    for u in times:
        n_i = np.sum(t >= u); d_i = np.sum((t == u) & (e == 1))
        S *= 1 - d_i / n_i; v += d_i / (n_i * (n_i - d_i)) if n_i > d_i else 0
        out.append((u, S, S * np.sqrt(v)))
    return pd.DataFrame(out, columns=["time", "S", "SE"])
kmh = km_by_hand(obs_t, event)
print("matches lifelines:", np.allclose(kmh.S.values, km.survival_function_.loc[kmh.time].values.ravel()))
fig, ax = plt.subplots()
ax.step(kmh.time, kmh.S, where="post", color=COLORS["blue"], label="Kaplan-Meier")
ax.fill_between(kmh.time, np.clip(kmh.S - 1.96 * kmh.SE, 0, 1), np.clip(kmh.S + 1.96 * kmh.SE, 0, 1), step="post", color=COLORS["blue"], alpha=0.2)
g = np.linspace(0, 10, 100); ax.plot(g, np.exp(-np.log(2) / 5 * g), color=COLORS["red"], ls="--", label="true S(t)")
cens = obs_t[event == 0]; ax.plot(cens, np.interp(cens, kmh.time, kmh.S), "|", color="black", ms=8, label="censored")
ax.set_xlabel("years"); ax.set_ylabel("S(t)"); ax.legend(); ax.set_title("Kaplan-Meier with Greenwood 95% band")
show(fig, "kaplan_meier")

# %% [markdown]
# **What you see.** The hand-made estimate equals the library's; the band widens
# in the right tail where few patients remain at risk.
#

# %% [markdown]
# ## 5. Log-rank test and Cox regression
#
# (eqs. (28.8)-(28.10)):
#
# $$Z = \frac{\sum_i (d_{1i} - E_{1i})}{\sqrt{\sum_i V_i}}, \quad E_{1i} = d_i\frac{n_{1i}}{n_i}; \qquad h_i(t) = h_0(t)\exp\big(\mathbf{x}_i^\top\boldsymbol\beta\big)$$
#
# where $d_{1i}$ are group-1 events at time $i$, $E_{1i}$ their [expectation](../../../docs/terms/expected-value.md) under
# $H_0$, $V_i$ the [hypergeometric](../../../docs/terms/hypergeometric-distribution.md) variance, $h_0$ an unspecified baseline hazard
# and $e^{\beta}$ the hazard ratio.
#
# **What this cell does.** Two groups with hazard ratio 0.5; runs the log-rank
# test and a Cox model, and plots both KM curves.

# %%
grp = np.repeat([0, 1], 100)
T2 = rng.exponential(5 / np.log(2) / np.where(grp == 1, 0.5, 1.0)); C2 = rng.uniform(0, 12, 200)
t2 = np.minimum(T2, C2); e2 = (T2 <= C2).astype(int)
lr = logrank_test(t2[grp == 0], t2[grp == 1], e2[grp == 0], e2[grp == 1])
cph = CoxPHFitter().fit(pd.DataFrame({"t": t2, "e": e2, "grp": grp}), "t", "e")
print(f"log-rank p = {lr.p_value:.4g};  Cox HR = {np.exp(cph.params_['grp']):.2f} (95% CI {np.exp(cph.confidence_intervals_.iloc[0, 0]):.2f}-{np.exp(cph.confidence_intervals_.iloc[0, 1]):.2f})")
fig, ax = plt.subplots()
for g, c, lab in [(0, "red", "control"), (1, "blue", "treated")]:
    KaplanMeierFitter().fit(t2[grp == g], e2[grp == g], label=lab).plot_survival_function(ax=ax, color=COLORS[c], ci_show=False)
ax.set_xlabel("years"); ax.set_ylabel("S(t)"); ax.set_title("Hazard ratio 0.5: treated patients have events at half the rate")
show(fig, "two_groups")

# %% [markdown]
# **What you see.** The curves separate and the log-rank p is small. The Cox
# hazard ratio is not exactly 0.5, but its 95% interval contains 0.5: about 80
# events cannot pin it down better (Example 2 shows how much it moves). A hazard ratio compares instantaneous event rates
# among those still at risk; it is not a ratio of survival times.
#

# %% [markdown]
# ### Example 1: Restricted mean survival time
#
# The RMST up to $\tau$ is the area under the survival curve (eq. (28.12)):
# $\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$.
#
# **Goal.** Compute RMST(5) from `kmh` of section 4 by summing rectangles
# under the step function, and compare with the exact value for the exponential,
# $(1 - e^{-5\lambda})/\lambda$ with $\lambda = \ln 2 / 5$.

# %%
tt = np.r_[0, kmh.time[kmh.time <= 5], 5]; ss = np.r_[1, kmh.S[kmh.time <= 5]]
rmst = np.sum(np.diff(tt) * ss)
lam_ = np.log(2) / 5
print(f"KM RMST(5) = {rmst:.3f};  exact {(1 - np.exp(-5 * lam_)) / lam_:.3f}")

# %% [markdown]
# **What you see.** The estimate is close to the exact value of 3.61 years. With
# 200 patients it cannot match exactly.
#
# **Why.** RMST is the average event-free time within the first 5 years:
# interpretable in years and valid without proportional hazards.
#

# %% [markdown]
# ### Example 2: A hazard ratio from rates
#
# **Goal.** For exponential data the hazard is constant: events / total
# follow-up time. Estimate it in each group of section 5 and take the ratio.
# Then repeat the study 1,000 times, with 100 and with 500 patients per group,
# to see how far one study can be from the true 0.5.

# %%
rate = [e2[grp == g].sum() / t2[grp == g].sum() for g in (0, 1)]
print(f"rates {np.round(rate, 3)};  ratio {rate[1] / rate[0]:.2f}")

def one_study(n_group):
    """Rate ratio and number of events of one simulated study."""
    g = np.repeat([0, 1], n_group)
    event_t = rng.exponential(5 / np.log(2) / np.where(g == 1, 0.5, 1.0)); cens_t = rng.uniform(0, 12, 2 * n_group)
    follow = np.minimum(event_t, cens_t); ev = event_t <= cens_t
    return ev[g == 1].sum() / follow[g == 1].sum() / (ev[g == 0].sum() / follow[g == 0].sum()), ev.sum()
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for n_group, col in [(100, "orange"), (500, "blue")]:
    ratios, events = np.array([one_study(n_group) for _ in range(1000)]).T
    lo_r, hi_r = np.quantile(ratios, [0.025, 0.975])
    print(f"{n_group} per group: about {events.mean():.0f} events; middle 95% of the ratios {lo_r:.2f} to {hi_r:.2f};"
          f"  SD of log ratio {np.log(ratios).std():.3f}, 2/sqrt(events) {2 / np.sqrt(events.mean()):.3f}")
    ax.hist(ratios, bins=np.linspace(0.2, 1, 60), alpha=0.6, color=COLORS[col], label=f"{n_group} per group")
ax.axvline(0.5, color="black", ls="--"); ax.set_xlabel("estimated hazard ratio (truth 0.5)"); ax.set_ylabel("studies"); ax.legend(fontsize=8)
ax.set_title("Few events, wide spread")
show(fig, "hazard_ratio_spread")

# %% [markdown]
# **What you see.** The ratio of rates is close to the Cox estimate of
# section 5. Across 1,000 studies with 100 patients per group (about 83 events), the
# ratio runs from about 0.3 to 0.75. With 500 per group (about 420 events) it
# runs from about 0.4 to 0.6.
#
# **Why.** The precision depends on the number of **events**, not of patients.
# With two equal groups the SE of the log hazard ratio is about
# $2/\sqrt{d}$, where $d$ is the total number of events; this is the idea behind
# the sample-size formula of Schoenfeld (1983). Censored patients contribute their follow-up time to the
# denominator, which is exactly what naive "proportion with an event" ignores.
#

# %% [markdown]
# ## What to take away
#
# 1. For repeated measures the question is the treatment x time interaction.
# 2. Separate between- and within-person effects.
# 3. Censoring must be modelled: use Kaplan-Meier, never drop or ignore it.
# 4. Log-rank compares curves; Cox gives hazard ratios.
# 5. RMST is an interpretable alternative when hazards are not proportional.
#
# ## Sources
#
# - Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. *Biometrics* 39(2):499-503. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6354290/)
#
# **Next:** [Module 31](31_prediction_and_validation.ipynb).
