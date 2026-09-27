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
# # Module 38: Meta-analysis and evidence synthesis
#
# **Curriculum link:** `stats.md` -> Topic 38, equations (38.1)-(38.7)
# ([Topic 38](../../../stats.md#topic-38-meta-analysis-and-evidence-synthesis))
# **Assumes:** `05`, `14`.
#
# **Next:** [Module 39 Conformal prediction](39_conformal_prediction.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | inverse-variance (fixed-effect) pooling, eq. (38.1) | weighted means |
# | heterogeneity: $Q$, $I^2$, $\tau^2$, eq. (38.2)-(38.4) | writing a small function that returns several results |
# | [random effects](../../../glossary.md#fixed-and-random-effects) and the [prediction interval](../../../glossary.md#prediction-interval), eq. (38.5)-(38.6) | drawing a forest plot |
# | publication [bias](../../../glossary.md#bias): funnel plots and Egger's test | regression on precision |
# | combining [p-values](../../../glossary.md#p-value) (Fisher), eq. (38.7) | the [chi-square distribution](../../../glossary.md#chi-square-distribution) |
#
# The story: several studies (or datasets) estimate the same effect. Pooling
# them is more than averaging: precise studies should count more, and when the
# studies disagree the question itself changes.
#
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show`, and the fill-in
# tools `___`, `exercise` and `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("38_meta_analysis")
rng = np.random.default_rng(38)

# %% [markdown]
# ## 1. The meta-analysis toolkit in one function
#
# **Fixed effect** (eq. (38.1)): every study estimates the same $\theta$;
#
# $$w_i = 1/\sigma_i^2,\qquad \hat\theta_{\text{FE}} = \frac{\sum w_i\hat\theta_i}{\sum w_i},\qquad \operatorname{Var}(\hat\theta_{\text{FE}}) = \frac{1}{\sum w_i}$$
#
# where $\hat\theta_i$ is study $i$'s estimate, $\sigma_i$ its [standard error](../../../glossary.md#standard-error) and
# $w_i$ its weight. **Heterogeneity** (eq. (38.2)-(38.4)):
# $Q = \sum w_i(\hat\theta_i - \hat\theta_{\text{FE}})^2$, which is
# $\chi^2_{k-1}$ if all studies share one $\theta$ ($k$ = number of studies);
# $I^2 = \max\{0, (Q-(k-1))/Q\}$, the share of variation beyond chance; and the
# DerSimonian-Laird between-study [variance](../../../glossary.md#variance)
# $\hat\tau^2 = \max\{0, (Q-(k-1))/(\sum w_i - \sum w_i^2/\sum w_i)\}$.
# **Random effects** (eq. (38.5)) re-weight with $w_i^* = 1/(\sigma_i^2 + \hat\tau^2)$,
# and the **prediction interval** for a new study (eq. (38.6)) is
# $\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \operatorname{Var}(\hat\theta_{\text{RE}})}$.
#
# **What this cell does.** Implements all of the above in `meta(est, se)` and a
# `forest` plotting function. **Inputs:** vectors of estimates and standard
# errors. **Output:** a dictionary / list of results (no figure yet).

# %%
def meta(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float); k = len(est)
    w = 1 / se ** 2
    fe = np.sum(w * est) / np.sum(w); se_fe = np.sqrt(1 / np.sum(w))                    # (38.1)
    Q = np.sum(w * (est - fe) ** 2)                                                     # (38.2)
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0                                  # (38.3)
    tau2 = max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))           # (38.4)
    ws = 1 / (se ** 2 + tau2)
    re = np.sum(ws * est) / np.sum(ws); se_re = np.sqrt(1 / np.sum(ws))                 # (38.5)
    half = st.t.ppf(0.975, k - 2) * np.sqrt(tau2 + se_re ** 2)                          # (38.6)
    return dict(fe=fe, se_fe=se_fe, Q=Q, p_Q=st.chi2.sf(Q, k - 1), I2=I2, tau2=tau2,
                re=re, se_re=se_re, pi_lo=re - half, pi_hi=re + half, w=w, ws=ws)

def forest(ax, est, se, m, title, weights=None):
    k = len(est); y = np.arange(k, 0, -1) + 3
    wts = m["w"] if weights is None else weights
    ax.hlines(y, est - 1.96 * se, est + 1.96 * se, color="black", lw=1)
    ax.scatter(est, y, marker="s", s=300 * wts / wts.max(), color=COLORS["blue"], zorder=3)
    rows = [("fixed effect", m["fe"], m["se_fe"], COLORS["orange"]), ("random effects", m["re"], m["se_re"], COLORS["red"])]
    for yy, (lab, c, s, col) in zip([2, 1], rows):
        ax.fill([c - 1.96 * s, c, c + 1.96 * s, c], [yy, yy + 0.3, yy, yy - 0.3], color=col)
    ax.hlines(0, m["pi_lo"], m["pi_hi"], color=COLORS["red"], lw=3)
    ax.set_yticks(list(y) + [2, 1, 0], [f"study {i + 1}" for i in range(k)] + ["fixed effect", "random effects", "prediction interval"])
    ax.axvline(0, color=COLORS["grey"], lw=0.8); ax.set_xlabel("effect (log fold change) with 95% CI"); ax.set_title(title)

# %% [markdown]
# ## 2. Consistent studies
#
# **What this cell does.** Simulates 8 studies of the same effect
# ($\theta = 0.4$, no heterogeneity) with sample sizes from 20 to 200 per arm
# (standard error $\sqrt{2/n}$); pools them and draws the forest plot.
# **Output:** a forest plot and a table.

# %%
k = 8; n_arm = rng.integers(20, 201, k); se1 = np.sqrt(2 / n_arm)
est1 = rng.normal(0.4, se1)
m1 = meta(est1, se1)
fig, ax = plt.subplots(figsize=(7, 4.5))
forest(ax, est1, se1, m1, f"Homogeneous: Q = {m1['Q']:.1f} (p = {m1['p_Q']:.2f}), I2 = {m1['I2']:.0%}")
show(fig, "forest_homogeneous")
show_table(pd.DataFrame({"n per arm": n_arm, "estimate": est1, "SE": se1, "weight share": m1["w"] / m1["w"].sum()}))

# %% [markdown]
# **What you see.** Larger studies have narrower intervals and bigger boxes
# (more weight). $Q$ is close to its [expected value](../../../glossary.md#expected-value) $k - 1 = 7$, so $I^2$ is
# near 0, fixed and random effects coincide, and the pooled interval is much
# narrower than any single study's.
#
# ## 3. When the studies disagree
#
# **What this cell does.** Same design, but each study's true effect is drawn
# from $\mathcal N(0.4, 0.3^2)$ (different populations, protocols or
# platforms). **Output:** a forest plot.

# %%
theta_i = rng.normal(0.4, 0.3, k); est2 = rng.normal(theta_i, se1)
m2 = meta(est2, se1)
fig, ax = plt.subplots(figsize=(7, 4.5))
forest(ax, est2, se1, m2, f"Heterogeneous: I2 = {m2['I2']:.0%}, tau = {np.sqrt(m2['tau2']):.2f}", weights=m2["ws"])
show(fig, "forest_heterogeneous")
show_table(pd.DataFrame({k_: [m2[k_]] for k_ in ["fe", "se_fe", "re", "se_re", "Q", "I2", "tau2", "pi_lo", "pi_hi"]}))

# %% [markdown]
# **What you see.** Intervals no longer overlap well; $I^2$ is large. The
# random-effects diamond is wider (it estimates the *mean* of a distribution of
# effects), box sizes are more equal (random-effects weights), and the
# prediction interval (red bar) is much wider still: it is where a new study's
# true effect is expected to fall, possibly on the other side of 0.
#
# **What this cell does.** Shows how $Q$ behaves: 2,000 [meta-analyses](../../../glossary.md#meta-analysis) of 8
# homogeneous studies, against the $\chi^2_7$ density, and 2,000 heterogeneous
# ones. **Output:** a figure.

# %%
Qh = np.array([meta(rng.normal(0.4, se1), se1)["Q"] for _ in range(2000)])
Qt = np.array([meta(rng.normal(rng.normal(0.4, 0.3, k), se1), se1)["Q"] for _ in range(2000)])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
b = np.linspace(0, 60, 61)
ax.hist(Qh, b, density=True, alpha=0.6, color=COLORS["blue"], label="homogeneous studies")
ax.hist(Qt, b, density=True, alpha=0.6, color=COLORS["red"], label="heterogeneous (tau = 0.3)")
ax.plot(b, st.chi2.pdf(b, k - 1), color="black", label="chi-square, 7 df")
ax.axvline(st.chi2.ppf(0.95, k - 1), ls="--", color=COLORS["grey"], label="5% critical value")
ax.set_xlabel("Cochran's Q"); ax.set_ylabel("density"); ax.legend(fontsize=8)
ax.set_title(f"Power of Q with 8 studies: {np.mean(Qt > st.chi2.ppf(0.95, k - 1)):.0%}")
show(fig, "q_distribution")

# %% [markdown]
# **What you see.** Under homogeneity $Q$ follows the $\chi^2_7$ curve. With
# real heterogeneity $Q$ shifts right, but with only 8 studies the test still
# misses it a fair fraction of the time: a non-significant $Q$ is not evidence
# of homogeneity. Report $\tau^2$, $I^2$ and the prediction interval instead.
#
# ## 4. Publication bias, and why random effects make it worse
#
# If small studies are published only when they find a large effect, the
# literature is biased and the bias sits in the small studies. A **funnel
# plot** (estimate against standard error) should be symmetric; **Egger's
# test** regresses $\hat\theta_i/\sigma_i$ on $1/\sigma_i$ and tests whether the
# intercept is 0.
#
# **What this cell does.** Simulates 80 studies of a small true effect (0.1);
# significant ones are always published, others only with probability 0.2.
# Draws the funnel plot of the published studies with both pooled estimates and
# runs Egger's test. **Output:** a figure.

# %%
n_all = rng.integers(10, 400, 80); se_all = np.sqrt(2 / n_all); est_all = rng.normal(0.1, se_all)
pub = (est_all / se_all > 1.96) | (rng.uniform(size=80) < 0.2)
ep, sp = est_all[pub], se_all[pub]; m4 = meta(ep, sp)
eg = st.linregress(1 / sp, ep / sp)
p_egger = 2 * st.t.sf(abs(eg.intercept / eg.intercept_stderr), pub.sum() - 2)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.scatter(est_all[~pub], se_all[~pub], s=14, facecolors="none", edgecolors=COLORS["grey"], label="unpublished")
ax.scatter(ep, sp, s=18, color=COLORS["blue"], label="published")
s_grid = np.linspace(0.001, se_all.max(), 50)
ax.plot(0.1 - 1.96 * s_grid, s_grid, ":", color="black"); ax.plot(0.1 + 1.96 * s_grid, s_grid, ":", color="black")
ax.axvline(0.1, color="black", label="true effect 0.1")
ax.axvline(m4["fe"], color=COLORS["orange"], ls="--", label=f"fixed effect {m4['fe']:.2f}")
ax.axvline(m4["re"], color=COLORS["red"], ls="--", label=f"random effects {m4['re']:.2f}")
ax.invert_yaxis(); ax.set_xlabel("estimate"); ax.set_ylabel("standard error (small studies at the bottom)")
ax.set_title(f"Funnel plot: Egger intercept p = {p_egger:.3f}"); ax.legend(fontsize=7, loc="lower right")
show(fig, "funnel")

# %% [markdown]
# **What you see.** The published small studies (bottom) sit to the right: the
# funnel is lopsided and Egger's intercept is significant. Both pooled
# estimates exceed the truth, and the random-effects one more so, because it
# gives the small biased studies more weight.
#
# ## 5. Combining p-values is a different question
#
# Fisher's method (eq. (38.7)) combines $k$ independent p-values:
#
# $$-2\sum_i \ln p_i \sim \chi^2_{2k}$$
#
# under the global null that **no** study has an effect, where $p_i$ is study
# $i$'s p-value. It gives no [effect size](../../../glossary.md#effect-size), no direction and no interval.
#
# **What this cell does.** Five studies: one very strong, four null; and five
# studies with moderate effects in opposite directions. Compares Fisher's
# combined p with the fixed-effect meta-analysis. **Output:** a table.

# %%
def fisher(p):
    return st.chi2.sf(-2 * np.sum(np.log(p)), 2 * len(p))
cases = {"one strong study + four nulls": (np.array([0.8, 0.02, -0.05, 0.03, 0.0]), np.full(5, 0.15)),
         "effects in opposite directions": (np.array([0.45, -0.45, 0.4, -0.4, 0.45]), np.full(5, 0.15))}
rows = []
for name, (e, s) in cases.items():
    p_two = 2 * st.norm.sf(np.abs(e / s)); mm = meta(e, s)
    rows.append([name, fisher(p_two), mm["fe"], 2 * st.norm.sf(abs(mm["fe"] / mm["se_fe"])), mm["I2"]])
show_table(pd.DataFrame(rows, columns=["scenario", "Fisher p (38.7)", "FE estimate", "FE p", "I2"]))

# %% [markdown]
# **What you see.** Fisher's method is highly significant in both scenarios:
# one strong study carries it, and it cannot tell that the effects in the
# second scenario point in opposite directions. The meta-analysis shows the
# direction and size, and $I^2$ flags the conflict. Use Fisher only when the
# question really is "did anything happen anywhere".
#
# %% [markdown]
# **What this cell does.** Draws the five study estimates with 95% intervals
# for each scenario. **Output:** a two-panel figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3.2), sharex=True)
for ax, (name, (e, s)) in zip(axs, cases.items()):
    ax.errorbar(e, range(5), xerr=1.96 * s, fmt="o", color=COLORS["blue"], capsize=3)
    ax.axvline(0, color="black", lw=0.8); ax.set_yticks(range(5), [f"study {k + 1}" for k in range(5)]); ax.set_title(name, fontsize=10)
    ax.invert_yaxis(); ax.set_xlabel("estimate (95% CI)")
show(fig, "fisher_scenarios")

# %% [markdown]
# **What you see.** Left: one study far from 0 and four at 0. Right: studies
# that disagree in sign. Fisher's method calls both significant; only the
# picture (and the meta-analysis with $I^2$) shows how different they are.
#
# # Problems
#
# ## Problem 1: Pool three studies by hand
#
# **Your task.** Estimates 0.2, 0.5, 0.3 with standard errors 0.1, 0.2, 0.1.
# Compute the fixed-effect estimate and its SE (eq. (38.1)).
#
# **What you should see.** 0.278 with SE 0.067.

# %%
with exercise():
    e1 = np.array([0.2, 0.5, 0.3]); s1 = np.array([0.1, 0.2, 0.1])
    w1 = 1 / s1 ** ___
    fe1 = np.sum(w1 * e1) / np.sum(w1)
    print(f"FE = {fe1:.3f}, SE = {np.sqrt(1 / np.sum(w1)):.3f}")
    check(fe1, meta(e1, s1)["fe"], what="FE estimate")
## SOLUTION (uncomment to check)
# e1 = np.array([0.2, 0.5, 0.3]); s1 = np.array([0.1, 0.2, 0.1])
# w1 = 1 / s1 ** 2
# fe1 = np.sum(w1 * e1) / np.sum(w1)
# print(f"FE = {fe1:.3f}, SE = {np.sqrt(1 / np.sum(w1)):.3f}")
# check(fe1, meta(e1, s1)["fe"], what="FE estimate")

# %% [markdown]
# **Explanation.** The imprecise study (SE 0.2) gets a quarter of the weight of
# each precise one, so the pooled value sits near 0.25-0.3.
#
# ## Problem 2: I-squared from Q
#
# **Your task.** A meta-analysis of $k = 8$ studies has $Q = 20$. Compute $I^2$
# (eq. (38.3)).
#
# **What you should see.** $I^2 = 0.65$.

# %%
with exercise():
    Q2, k2 = 20, 8
    I2 = max(0, (Q2 - (k2 - ___)) / Q2)
    print(f"I2 = {I2:.2f}")
## SOLUTION (uncomment to check)
# Q2, k2 = 20, 8
# I2 = max(0, (Q2 - (k2 - 1)) / Q2)
# print(f"I2 = {I2:.2f}")

# %% [markdown]
# **Explanation.** $Q$ would average $k - 1 = 7$ without heterogeneity; the
# excess 13 out of 20 is attributed to real differences between studies.
#
# ## Problem 3: Fisher's combined p-value
#
# **Your task.** Combine $p = 0.04, 0.10, 0.20$ with eq. (38.7).
#
# **What you should see.** Statistic 14.26 on 6 df, combined $p = 0.027$.

# %%
with exercise():
    p3 = np.array([0.04, 0.10, 0.20])
    X2 = -2 * np.sum(np.log(___))
    print(f"statistic {X2:.2f} on {2 * len(p3)} df;  combined p = {st.chi2.sf(X2, 2 * len(p3)):.3f}")
## SOLUTION (uncomment to check)
# p3 = np.array([0.04, 0.10, 0.20])
# X2 = -2 * np.sum(np.log(p3))
# print(f"statistic {X2:.2f} on {2 * len(p3)} df;  combined p = {st.chi2.sf(X2, 2 * len(p3)):.3f}")

# %% [markdown]
# **Explanation.** Three individually weak results combine into evidence that
# *something* is non-null, but not what or how large.
#
# ## What to take away
#
# 1. Pool with inverse-variance weights; precise studies count more.
# 2. Report $\tau^2$, $I^2$ and a prediction interval, not just the pooled point.
# 3. Random effects change the question to "the mean of a distribution of
#    effects" and up-weight small studies.
# 4. Check funnel asymmetry before trusting any pooled estimate.
# 5. Combining p-values answers only "did anything happen anywhere".
#
# **Next:** [Module 39](39_conformal_prediction.ipynb).
