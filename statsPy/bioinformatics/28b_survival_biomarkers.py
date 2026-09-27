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
# # Applied 28b: Survival analysis with molecular biomarkers
#
# **Curriculum link:** `stats.md` -> Topic 28, equations (28.6)-(28.12)
# ([Topic 28](../../../stats.md#topic-28-time-course-longitudinal-and-survival-data))
# **Core modules used:** 28a (survival), 31 (validation), 32 ([bias](../../../glossary.md#bias)), 08 (multiplicity)
#
# **Next:** [Applied 29 Gene set enrichment](29_gene_set_enrichment.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | a TCGA-style cohort: tumour expression plus overall survival |
# | **Assay** | gene expression (standardised log2 [CPM](../../../glossary.md#tpm-and-cpm)) + time to death with [censoring](../../../glossary.md#censoring) |
# | **Key threats** | optimal cut-point bias, [overfitting](../../../glossary.md#overfitting), [immortal time](../../../glossary.md#selection-bias-and-immortal-time) |
# | **Here** | 300 patients, 200 genes, one truly prognostic gene (HR 1.6 per SD) |
#
# **The question.** Which genes predict survival, and how well does a score
# built from them predict for new patients?
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Kaplan-Meier](../../../glossary.md#kaplan-meier-curve) with an at-risk table, eq. (28.6)-(28.7) | `lifelines.KaplanMeierFitter` |
# | gene-wise Cox screening, eq. (28.9)-(28.10) | `CoxPHFitter` in a loop |
# | the optimal cut-point trap | scanning [log-rank tests](../../../glossary.md#log-rank-test) |
# | RMST, eq. (28.12); proportional [hazards](../../../glossary.md#hazard-and-hazard-ratio) check, eq. (28.11) | area under a step function |
# | building and validating a risk score (C-index) | train/test split |
# | immortal time bias and landmark analysis | time-dependent classification |
#
# **Where this fits.** The survival machinery of Module 28a meets high-
# dimensional biomarkers: screening many genes, building and validating risk
# scores (Module 31), and avoiding biases specific to time-to-event data.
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
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index

OUT = setup("28b_survival_biomarkers")
rng = np.random.default_rng(282)

# %% [markdown]
# ## 1. A molecular survival cohort
#
# Proportional hazards (eq. (28.9)): $h_i(t) = h_0(t)\exp(\mathbf x_i^\top\boldsymbol\beta)$,
# where $h_0$ is the baseline hazard and $\mathbf x_i$ patient $i$'s
# [covariates](../../../glossary.md#covariate). We simulate exponential survival with gene 1 raising the hazard
# by $\exp(0.47) = 1.6$ per SD, plus [uniform](../../../glossary.md#uniform-distribution) censoring.
#
# **What this cell does.** Simulates the cohort and draws Kaplan-Meier curves
# (eq. (28.6), $\hat S(t) = \prod_{t_i\le t}(1 - d_i/n_i)$, with $d_i$ deaths
# and $n_i$ at risk at time $t_i$) for thirds of gene 1, with the number at
# risk below. **Output:** a figure.

# %%
n, G = 300, 200
X = rng.normal(size=(n, G))
T_event = rng.exponential(1 / (0.15 * np.exp(0.47 * X[:, 0])))
C = rng.uniform(2, 10, n)
time, event = np.minimum(T_event, C), (T_event <= C).astype(int)
print(f"{event.sum()} deaths among {n} patients")
tert = np.digitize(X[:, 0], np.quantile(X[:, 0], [1 / 3, 2 / 3]))
fig, ax = plt.subplots(figsize=(7, 4.4))
ticks = [0, 2, 4, 6, 8]
for k, (lab, col) in enumerate(zip(["low", "middle", "high"], ["blue", "grey", "red"])):
    km = KaplanMeierFitter().fit(time[tert == k], event[tert == k], label=f"gene 1 {lab}")
    km.plot_survival_function(ax=ax, color=COLORS[col], ci_show=False)
    for t_ in ticks:
        ax.text(t_, -0.12 - 0.06 * k, str(np.sum(time[tert == k] >= t_)), color=COLORS[col], ha="center", fontsize=8, transform=ax.get_xaxis_transform())
ax.text(-0.9, -0.06, "at risk:", fontsize=8, transform=ax.get_xaxis_transform())
ax.set_xlabel(""); ax.set_ylabel("survival probability"); ax.set_title("Kaplan-Meier by thirds of gene 1 (time in years)")
fig.subplots_adjust(bottom=0.3)
show(fig, "km_gene1")

# %% [markdown]
# **What you see.** Patients with high gene 1 die sooner. The at-risk numbers
# show how quickly information thins out at later times: the right-hand end of
# a KM curve rests on few patients.
#
# ## 2. Gene-wise Cox screening
#
# For each gene fit a Cox model (eq. (28.9)); $\hat\beta$ maximises the partial
# [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) (eq. (28.10)), which compares each patient who dies with those
# still at risk at that time. $\exp(\hat\beta)$ is the hazard ratio per SD.
#
# **What this cell does.** Fits 200 one-gene Cox models, applies [BH](../../../glossary.md#benjamini-hochberg), and plots
# log hazard ratio against $-\log_{10} p$. **Output:** a figure.

# %%
def cox_one(x, t_, e_):
    df = pd.DataFrame({"x": x, "T": t_, "E": e_})
    f = CoxPHFitter().fit(df, "T", "E"); return f.params_["x"], f.summary.loc["x", "p"]
cox = np.array([cox_one(X[:, g], time, event) for g in range(G)])
padj = np.minimum(1, np.minimum.accumulate((np.sort(cox[:, 1]) * G / np.arange(1, G + 1))[::-1])[::-1])[np.argsort(np.argsort(cox[:, 1]))]
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(cox[1:, 0], -np.log10(cox[1:, 1]), s=10, color=COLORS["grey"], label="null genes")
ax.scatter(cox[0, 0], -np.log10(cox[0, 1]), s=50, color=COLORS["red"], label="gene 1 (true HR 1.6)")
ax.axhline(-np.log10(0.05 / G), ls="--", color=COLORS["blue"], label="Bonferroni 0.05")
ax.set_xlabel("log hazard ratio per SD"); ax.set_ylabel("-log10 p"); ax.legend(fontsize=8); ax.set_title(f"{np.sum(padj < 0.05)} gene(s) at FDR 0.05")
show(fig, "cox_screen")

# %% [markdown]
# **What you see.** Gene 1 stands far above the rest; the null genes form a
# symmetric cloud near 0 with a few nominal [p-values](../../../glossary.md#p-value) below 0.05, as expected
# among 199 null tests.
#
# ## 3. The optimal cut-point trap
#
# **What this cell does.** For each of 199 **null** genes, splits patients
# into high and low at every 5th percentile from the 20th to the 80th, runs a
# log-rank test at each, and keeps the smallest p-value (the "optimal"
# cut-point). **Output:** a [histogram](../../../glossary.md#histogram) of those minimum p-values.

# %%
cuts = np.arange(20, 81, 5)
def min_p(x):
    ps = []
    for c_ in cuts:
        hi = x > np.percentile(x, c_)
        ps.append(logrank_test(time[hi], time[~hi], event[hi], event[~hi]).p_value)
    return min(ps)
minp = np.array([min_p(X[:, g]) for g in range(1, G)])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.hist(minp, bins=20, range=(0, 1), color=COLORS["red"]); ax.axhline((G - 1) / 20, ls="--", color="black", label="what valid p-values would give")
ax.set_xlabel("smallest log-rank p over 13 cut-points (null genes)"); ax.set_ylabel("genes"); ax.legend(fontsize=8)
ax.set_title(f"{np.mean(minp < 0.05):.0%} of null genes 'significant' at 0.05")
show(fig, "cutpoint_trap")

# %% [markdown]
# **What you see.** Instead of a flat histogram, the minimum p-values pile up
# near 0: several times the nominal 5% of null genes look prognostic. Keep the
# biomarker continuous, or fix the cut-point in advance and validate it
# elsewhere.
#
# ## 4. RMST and the proportional hazards check
#
# The restricted mean survival time (eq. (28.12)),
# $\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$, is the average survival time up
# to a horizon $\tau$: the area under the KM curve. It needs no proportional
# hazards assumption and is in years, which patients understand. The PH
# assumption itself is checked with scaled Schoenfeld [residuals](../../../glossary.md#residual) (eq. (28.11)).
#
# **What this cell does.** Splits at the median of gene 1 (pre-specified),
# computes RMST to 8 years in each group from the KM step function, and runs
# the PH test. **Output:** a figure and test results.

# %%
def km_steps(t_, e_):
    km = KaplanMeierFitter().fit(t_, e_); sf = km.survival_function_
    return sf.index.values, sf.iloc[:, 0].values
def rmst(t_, e_, tau):
    tt, ss = km_steps(t_, e_); tt = np.append(tt[tt < tau], tau); ss = ss[: len(tt) - 1]
    return np.sum(np.diff(tt) * ss)                                          # area under the step function
hi = X[:, 0] > np.median(X[:, 0]); tau = 8
r_hi, r_lo = rmst(time[hi], event[hi], tau), rmst(time[~hi], event[~hi], tau)
fig, ax = plt.subplots(figsize=(6.5, 4))
for m_, col, lab, r_ in [(~hi, "blue", "low", r_lo), (hi, "red", "high", r_hi)]:
    tt, ss = km_steps(time[m_], event[m_]); keep = tt <= tau
    ax.step(tt[keep], ss[keep], where="post", color=COLORS[col], label=f"gene 1 {lab}: RMST {r_:.2f} y")
    ax.fill_between(tt[keep], ss[keep], step="post", color=COLORS[col], alpha=0.12)
ax.set_xlim(0, tau); ax.set_xlabel("years"); ax.set_ylabel("survival probability"); ax.legend(fontsize=8)
ax.set_title(f"RMST difference to {tau} years: {r_lo - r_hi:.2f} years")
show(fig, "rmst")
ph = CoxPHFitter().fit(pd.DataFrame({"gene1": X[:, 0], "T": time, "E": event}), "T", "E")
from lifelines.statistics import proportional_hazard_test
print(f"PH test for gene 1 (Schoenfeld residuals): p = {proportional_hazard_test(ph, pd.DataFrame({'gene1': X[:, 0], 'T': time, 'E': event})).p_value[0]:.3f}")

# %% [markdown]
# **What you see.** Patients with low gene 1 live on average about a year
# longer within the first 8 years (the gap between shaded areas). The PH test
# is not significant, as expected: the simulation has proportional hazards.
#
# ## 5. Building and validating a risk score
#
# **What this cell does.** Splits patients into training (200) and test
# (100). Selects the 10 genes with the smallest Cox p-values, fits a
# multivariable Cox model, and computes the C-index (the probability that of
# two patients the one who dies first has the higher risk score; 0.5 is a
# coin flip): (a) in the training set, (b) in the test set when genes were
# selected on everyone (leak), (c) in the test set with selection on training
# data only. **Output:** a figure.

# %%
train = rng.permutation(n) < 200
def risk_score(sel_rows, fit_rows, eval_rows):
    ps = np.array([cox_one(X[sel_rows, g], time[sel_rows], event[sel_rows])[1] for g in range(G)]); top10 = np.argsort(ps)[:10]
    df = pd.DataFrame(X[:, top10], columns=[f"g{g}" for g in top10]); df["T"], df["E"] = time, event
    f = CoxPHFitter(penalizer=0.01).fit(df[fit_rows], "T", "E")
    risk = f.predict_partial_hazard(df[eval_rows]).values
    return concordance_index(time[eval_rows], -risk, event[eval_rows])
cidx = {"training data\n(same patients)": risk_score(train, train, train),
        "test, genes chosen\non everyone (leak)": risk_score(np.ones(n, bool), train, ~train),
        "test, honest": risk_score(train, train, ~train)}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.bar(list(cidx), list(cidx.values()), color=[COLORS["red"], COLORS["orange"], COLORS["blue"]]); ax.axhline(0.5, ls="--", color="black")
ax.set_ylim(0.4, 0.9); ax.set_ylabel("C-index"); ax.set_title("Only the honest split tells you what to expect")
show(fig, "cindex")

# %% [markdown]
# **What you see.** The training C-index is flattering because nine of the ten
# genes were chosen for fitting noise; the honest test C-index is lower and
# reflects mostly gene 1. Selecting genes on all patients before splitting
# leaks too (Module 31).
#
# ## 6. Immortal time bias
#
# **What this cell does.** Simulates 400 patients whose survival does **not**
# depend on treatment response. Response happens at a random time; a patient
# who dies first can never become a "responder". Compares (a) responders versus
# non-responders from time 0, and (b) a landmark analysis at 1 year: only
# patients alive at 1 year, classified by response by then, followed from 1
# year. **Output:** a two-panel figure.

# %%
n6 = 400
Td = rng.exponential(1 / 0.2, n6); Tr = rng.exponential(1 / 0.5, n6); Cc = np.full(n6, 10.0)
t6, e6 = np.minimum(Td, Cc), (Td <= Cc).astype(int)
resp = Tr < t6                                                          # responded before death/censoring
land = t6 > 1.0; resp_l = (Tr < 1.0)[land]                             # landmark at 1 year
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
for ax, (tt, ee, grp, title, off) in zip(axs, [(t6, e6, resp, "From time 0: responders look protected", 0.0),
                                                (t6[land], e6[land], resp_l, "Landmark at 1 year: no difference", 1.0)]):
    for g_, col, lab in [(True, "green", "responders"), (False, "grey", "non-responders")]:
        KaplanMeierFitter().fit(tt[grp == g_] - off, ee[grp == g_], label=lab).plot_survival_function(ax=ax, color=COLORS[col], ci_show=False)
    p_ = logrank_test(tt[grp] - off, tt[~grp] - off, ee[grp], ee[~grp]).p_value
    ax.set_title(f"{title}\nlog-rank p = {p_:.2g}", fontsize=10); ax.set_xlabel("years from start of follow-up")
axs[0].set_ylabel("survival probability")
show(fig, "immortal_time")

# %% [markdown]
# **What you see.** From time 0, responders survive far longer, yet response
# does nothing here: responders simply had to live long enough to respond.
# From a landmark, with status fixed at the landmark, the curves overlap.
# Time-dependent covariates are the other correct approach.
#
# # Problems
#
# ## Problem 1: Events, not patients
#
# **Your task.** Schoenfeld's formula gives the number of **events** needed to
# detect a hazard ratio HR with a 1:1 split:
# $d = (z_{1-\alpha/2} + z_{1-\beta})^2 / (p(1-p)(\log \mathrm{HR})^2)$ with
# $p = 0.5$. Compute $d$ for HR = 1.5, $\alpha = 0.05$, [power](../../../glossary.md#power) 0.8.
#
# **What you should see.** About 191 events.

# %%
with exercise():
    za, zb, HR = st.norm.ppf(0.975), st.norm.ppf(0.8), 1.5
    d_needed = (za + zb) ** 2 / (0.25 * np.log(___) ** 2)
    print(f"events needed: {d_needed:.0f}")
## SOLUTION (uncomment to check)
# za, zb, HR = st.norm.ppf(0.975), st.norm.ppf(0.8), 1.5
# d_needed = (za + zb) ** 2 / (0.25 * np.log(HR) ** 2)
# print(f"events needed: {d_needed:.0f}")

# %% [markdown]
# **Explanation.** Power depends on events. A cohort of 1,000 patients with 50
# deaths is a small study.
#
# ## Problem 2: RMST by hand
#
# **Your task.** A survival curve is 1 on [0, 1), 0.8 on [1, 3) and 0.5 on
# [3, 5). Compute RMST(5) (eq. (28.12)).
#
# **What you should see.** 3.6 years.

# %%
with exercise():
    widths, heights = np.array([1, 2, 2]), np.array([1.0, 0.8, ___])
    print(f"RMST(5) = {np.sum(widths * heights):.1f} years")
## SOLUTION (uncomment to check)
# widths, heights = np.array([1, 2, 2]), np.array([1.0, 0.8, 0.5])
# print(f"RMST(5) = {np.sum(widths * heights):.1f} years")

# %% [markdown]
# **Explanation.** RMST is the area under the step function: width x height,
# summed.
#
# ## Problem 3: Hazard ratios per SD
#
# **Your task.** A Cox coefficient is 0.47 per SD of expression. Compute the
# HR per SD and per 2 SD.
#
# **What you should see.** 1.60 and 2.56.

# %%
with exercise():
    b3 = 0.47
    print(f"HR per SD = {np.exp(b3):.2f};  per 2 SD = {np.exp(___ * b3):.2f}")
## SOLUTION (uncomment to check)
# b3 = 0.47
# print(f"HR per SD = {np.exp(b3):.2f};  per 2 SD = {np.exp(2 * b3):.2f}")

# %% [markdown]
# **Explanation.** Effects multiply on the hazard scale: two SD is $1.6^2$.
#
# ## What to take away
#
# 1. Show KM curves with at-risk numbers; power depends on events.
# 2. Screen genes with continuous Cox models and control [FDR](../../../glossary.md#false-discovery-rate).
# 3. Never report an "optimal" cut-point p-value.
# 4. Report RMST alongside hazard ratios and check proportional hazards.
# 5. Validate risk scores on patients not used to build them.
# 6. Avoid immortal time bias with landmarks or time-dependent covariates.
#
# **Next:** [Applied 29](29_gene_set_enrichment.ipynb).
