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
# **Curriculum link:** `stats.md` -> Topic 32, equations (32.1)-(32.8)
# ([Topic 32](../../../stats.md#topic-32-causal-inference-for-observational-bioinformatics))
# **Assumes:** `01`, `11`, `13`.
#
# **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [confounder](../../../glossary.md#confounder), [mediator](../../../glossary.md#mediator), [collider](../../../glossary.md#collider): when to adjust | simulating from a causal diagram; regression with and without a [covariate](../../../glossary.md#covariate) |
# | selection on a collider | boolean filtering of a data frame |
# | ATE and ATT, eq. (32.1); standardisation, eq. (32.2)-(32.2a) | predicting under a counterfactual treatment |
# | [propensity score](../../../glossary.md#propensity-score), IPTW and AIPW, eq. (32.3)-(32.5) | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio); weighted means |
# | overlap and balance diagnostics | mirrored [histograms](../../../glossary.md#histogram); standardised mean differences |
# | mediation, eq. (32.6)-(32.7); [E-value](../../../glossary.md#e-value-sensitivity-analysis), eq. (32.8) | products of coefficients |
#
# The story: in observational data, "treated" and "untreated" samples differ in
# more than the treatment. Which variables to adjust for is decided by the causal
# structure, not by the data or by [p-values](../../../glossary.md#p-value).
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
import statsmodels.api as sm

OUT = setup("32_causal_inference")
rng = np.random.default_rng(32)

# %% [markdown]
# ## 1. Three elementary structures
#
# A causal diagram (DAG) draws an arrow from cause to effect. With exposure $A$,
# outcome $Y$ and a third variable:
#
# - **confounder** $Z$: $A \leftarrow Z \rightarrow Y$. Adjust for it.
# - **mediator** $M$: $A \rightarrow M \rightarrow Y$. Do not adjust if you want the total effect.
# - **collider** $C$: $A \rightarrow C \leftarrow Y$. Never adjust (or select) on it.
#
# **What this cell does.** Draws the three diagrams. **Output:** a figure.

# %%
def dag(ax, title, pos, edges):
    for a, b in edges:
        ax.annotate("", xy=pos[b], xytext=pos[a],
                    arrowprops=dict(arrowstyle="-|>", lw=1.5, color="black", shrinkA=16, shrinkB=16))
    for k, (x, y) in pos.items():
        ax.text(x, y, k, ha="center", va="center", fontsize=14,
                bbox=dict(boxstyle="circle", fc="white", ec=COLORS["blue"] if k in "AY" else COLORS["orange"]))
    ax.set_xlim(-0.3, 1.3); ax.set_ylim(-0.4, 1.3); ax.axis("off"); ax.set_title(title)
fig, axs = plt.subplots(1, 3, figsize=(10, 3.2))
dag(axs[0], "Confounder: adjust", {"A": (0, 0), "Y": (1, 0), "Z": (0.5, 0.9)}, [("Z", "A"), ("Z", "Y"), ("A", "Y")])
dag(axs[1], "Mediator: do not adjust\n(for the total effect)", {"A": (0, 0), "Y": (1, 0), "M": (0.5, 0.9)}, [("A", "M"), ("M", "Y"), ("A", "Y")])
dag(axs[2], "Collider: never adjust", {"A": (0, 0), "Y": (1, 0), "C": (0.5, 0.9)}, [("A", "C"), ("Y", "C"), ("A", "Y")])
show(fig, "dags")

# %% [markdown]
# **What this cell does.** Simulates 5,000 samples from each diagram with a
# direct effect of $A$ on $Y$ of 1 (the mediator adds an indirect effect of 1,
# so its total effect is 2). Fits $Y \sim A$ and $Y \sim A + \text{third}$ and
# plots the coefficient of $A$. **Output:** a table and a figure.

# %%
def coef_A(Y, *cols):
    """Least squares coefficient of the first column (A) with an intercept."""
    X = np.column_stack([np.ones(len(Y)), *cols])
    return np.linalg.lstsq(X, Y, rcond=None)[0][1]
N = 5000; e = lambda: rng.normal(size=N)
Z = e(); A = Z + e(); Y = 1 * A + 2 * Z + e()                 # confounder
r_conf = (1, coef_A(Y, A), coef_A(Y, A, Z))
A = e(); M = A + e(); Y = 1 * A + 1 * M + e()                 # mediator: total effect 2
r_med = (2, coef_A(Y, A), coef_A(Y, A, M))
A = e(); Y = 1 * A + e(); C = A + Y + e()                     # collider
r_col = (1, coef_A(Y, A), coef_A(Y, A, C))
tab = pd.DataFrame([r_conf, r_med, r_col], columns=["true total effect", "Y ~ A", "Y ~ A + third"],
                   index=["confounder Z", "mediator M", "collider C"])
show_table(tab)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for i, (name, row) in enumerate(tab.iterrows()):
    ax.plot(row.iloc[0], i, "k|", ms=22, mew=2)
    ax.plot(row.iloc[1], i + 0.12, "o", color=COLORS["blue"], label="Y ~ A" if i == 0 else None)
    ax.plot(row.iloc[2], i - 0.12, "s", color=COLORS["red"], label="Y ~ A + third" if i == 0 else None)
ax.set_yticks(range(3), tab.index); ax.invert_yaxis(); ax.set_xlabel("estimated effect of A (bar = truth)")
ax.set_title("Adjusting helps, hurts or changes the question"); ax.legend(fontsize=8, loc="lower right")
show(fig, "adjust_or_not")

# %% [markdown]
# **What you see.** Confounder: unadjusted is [biased](../../../glossary.md#bias) (about 2), adjusted is 1.
# Mediator: unadjusted gives the total effect 2; adjusting gives the direct
# effect 1, a different question. Collider: unadjusted is right (1); adjusting
# for $C$ creates bias (here it wipes out the effect: about 0). The same regression
# command gives the right or wrong answer depending on the diagram.
#
# ## 2. Selecting samples on a collider
#
# Selection is conditioning. If samples enter a study (or pass QC) because of
# two causes, those causes become associated among the selected.
#
# **What this cell does.** Two independent traits, "disease severity" and "RNA
# quality", both raise the chance a biopsy is sequenced (their sum above a
# threshold). Plots all samples and the selected ones, with [correlations](../../../glossary.md#correlation).
# **Output:** a figure.

# %%
sev, qual = rng.normal(size=2000), rng.normal(size=2000)
keep = sev + qual + rng.normal(0, 0.5, 2000) > 1.2
fig, ax = plt.subplots(figsize=(5.5, 4.2))
ax.scatter(sev[~keep], qual[~keep], s=6, color=COLORS["grey"], alpha=0.4, label=f"not sequenced (r = {np.corrcoef(sev, qual)[0, 1]:.2f} overall)")
ax.scatter(sev[keep], qual[keep], s=8, color=COLORS["red"], label=f"sequenced (r = {np.corrcoef(sev[keep], qual[keep])[0, 1]:.2f})")
ax.set_xlabel("disease severity"); ax.set_ylabel("RNA quality"); ax.legend(fontsize=8, loc="lower left")
ax.set_title("Selection creates a correlation that is not there")
show(fig, "collider_selection")

# %% [markdown]
# **What you see.** Overall the traits are unrelated; among sequenced samples
# they are negatively correlated, so "severe cases have worse RNA" would be a
# selection artefact.
#
# ## 3. Estimating an average treatment effect
#
# With potential outcomes $Y(1)$, $Y(0)$ (eq. (1.1)), the [estimands](../../../glossary.md#estimand) are
# (eq. (32.1)) $\mathrm{ATE} = \mathbb E[Y(1)-Y(0)]$ over everyone and
# $\mathrm{ATT} = \mathbb E[Y(1)-Y(0)\mid A=1]$ over the treated. Given the
# confounders $\mathbf Z$, three [estimators](../../../glossary.md#estimator):
#
# **Standardisation (g-formula, eq. (32.2a)).**
# $\mathbb E[Y(a)] = \sum_{\mathbf z}\mathbb E[Y\mid A=a,\mathbf Z=\mathbf z]\Pr(\mathbf Z=\mathbf z)$:
# fit an outcome model, predict every sample under $a = 1$ and under $a = 0$,
# average the difference.
#
# **IPTW (eq. (32.3)-(32.4)).** The propensity score is
# $e(\mathbf Z) = \Pr(A=1\mid\mathbf Z)$. Weight each sample by
# $w_i = A_i/\hat e_i + (1-A_i)/(1-\hat e_i)$ and compute
# $\widehat{\mathrm{ATE}} = \frac1n\sum_i w_i(2A_i-1)Y_i$, where $A_i \in \{0,1\}$
# and $\hat e_i$ is the fitted propensity.
#
# **AIPW (eq. (32.5)).** Adds the IPTW-weighted [residuals](../../../glossary.md#residual) to the standardisation
# estimate, with $\hat m_a(\mathbf Z)$ the outcome model's prediction under
# treatment $a$; it is consistent if *either* model is right.
#
# **What this cell does.** Simulates 2,000 patients where older patients and
# smokers are more often treated and also have worse outcomes; the true ATE is
# 2. Fits the propensity model (logistic regression) and the outcome model
# ([linear regression](../../../glossary.md#linear-regression)); computes the naive difference and the three estimators.
# **Output:** a table and a figure.

# %%
n = 2000
age = rng.normal(50, 10, n); smoke = rng.binomial(1, 0.3, n)
e_true = 1 / (1 + np.exp(-(-0.5 + 0.08 * (age - 50) + 1.0 * smoke)))
A = rng.binomial(1, e_true)
Y = 2 * A + 0.1 * (age - 50) + 1.5 * smoke + rng.normal(0, 1, n)       # true ATE = 2
Zm = sm.add_constant(np.column_stack([age, smoke]))
e_hat = sm.GLM(A, Zm, family=sm.families.Binomial()).fit().predict(Zm)  # (32.3)
out = sm.OLS(Y, np.column_stack([Zm, A])).fit()                          # outcome model
m1 = out.predict(np.column_stack([Zm, np.ones(n)])); m0 = out.predict(np.column_stack([Zm, np.zeros(n)]))
w = A / e_hat + (1 - A) / (1 - e_hat)
est = {"naive difference": Y[A == 1].mean() - Y[A == 0].mean(),
       "standardisation (32.2a)": np.mean(m1 - m0),
       "IPTW (32.4)": np.mean(w * (2 * A - 1) * Y),
       "AIPW (32.5)": np.mean(m1 - m0 + A * (Y - m1) / e_hat - (1 - A) * (Y - m0) / (1 - e_hat))}
show_table(pd.DataFrame({"estimate": est}))
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.barh(list(est), list(est.values()), color=[COLORS["red"]] + [COLORS["blue"]] * 3)
ax.axvline(2, ls="--", color="black"); ax.invert_yaxis(); ax.set_xlabel("estimated ATE (dashed = truth 2)")
ax.set_title("Adjusting for the confounders recovers the effect")
show(fig, "ate_estimates")

# %% [markdown]
# **What you see.** The naive difference is inflated because treated patients
# are older and smoke more; all three adjusted estimators are close to 2. They
# agree here because both models are correctly specified; AIPW's advantage shows
# when one of them is wrong.
#
# ## 4. Overlap and balance
#
# IPTW needs **positivity**: every kind of patient could have received either
# treatment. Check it by plotting the propensity distributions by arm. Check
# **balance** with the standardised mean difference of each covariate,
# $\mathrm{SMD} = (\bar z_1 - \bar z_0)/\sqrt{(s_1^2 + s_0^2)/2}$, where
# $\bar z_a$ and $s_a^2$ are the (weighted) mean and [variance](../../../glossary.md#variance) in arm $a$; aim for
# $|\mathrm{SMD}| < 0.1$. Do not use p-values for balance; they depend on $n$.
#
# **What this cell does.** Mirrored histograms of $\hat e$ by arm, and SMDs
# before and after weighting (a "Love plot"). **Output:** a two-panel figure.

# %%
def smd(z, A, w=None):
    w = np.ones(len(z)) if w is None else w
    mu = [np.average(z[A == a], weights=w[A == a]) for a in (1, 0)]
    var = [np.average((z[A == a] - mu[i]) ** 2, weights=w[A == a]) for i, a in enumerate((1, 0))]
    return (mu[0] - mu[1]) / np.sqrt((var[0] + var[1]) / 2)
bal = pd.DataFrame({"before": [smd(age, A), smd(smoke, A)], "after IPTW": [smd(age, A, w), smd(smoke, A, w)]}, index=["age", "smoke"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
bins = np.linspace(0, 1, 31)
ax1.hist(e_hat[A == 1], bins, color=COLORS["red"], label="treated")
ax1.hist(e_hat[A == 0], bins, weights=-np.ones((A == 0).sum()), color=COLORS["blue"], label="control (drawn downwards)")
ax1.axhline(0, color="black", lw=0.6); ax1.set_xlabel("estimated propensity score"); ax1.set_ylabel("count")
ax1.set_title("Overlap: both arms span the same range"); ax1.legend(fontsize=8)
for i, v in enumerate(bal.index):
    ax2.plot(bal.loc[v], [i, i], color=COLORS["grey"])
    ax2.plot(bal.loc[v, "before"], i, "o", color=COLORS["red"], label="before" if i == 0 else None)
    ax2.plot(bal.loc[v, "after IPTW"], i, "s", color=COLORS["blue"], label="after IPTW" if i == 0 else None)
ax2.axvline(0.1, ls="--", color=COLORS["grey"]); ax2.axvline(-0.1, ls="--", color=COLORS["grey"])
ax2.set_yticks(range(2), bal.index); ax2.set_ylim(-0.6, 1.6); ax2.set_xlabel("standardised mean difference")
ax2.set_title("Balance (Love plot)"); ax2.legend(fontsize=8)
show(fig, "overlap_balance")
show_table(bal)

# %% [markdown]
# **What you see.** The arms overlap (no propensities piled at 0 or 1), and
# weighting shrinks both SMDs from well above 0.1 to about 0. If one arm had
# propensities near 0 or 1, weights would explode; restrict to the region of
# common support rather than extrapolate.
#
# ## 5. Mediation: splitting a total effect
#
# The total effect splits into a natural direct and indirect effect
# (eq. (32.6)-(32.7)): $\mathrm{TE} = \mathrm{NDE} + \mathrm{NIE}$, with
# $\mathrm{NIE} = \mathbb E[Y(1, M(1))] - \mathbb E[Y(1, M(0))]$, where
# $Y(a, m)$ is the outcome under exposure $a$ with the mediator set to $m$, and
# $M(a)$ is the mediator value under exposure $a$. In linear models without
# [interaction](../../../glossary.md#interaction), with $M = \alpha_0 + a A$ and $Y = \beta_0 + c' A + b M$, this
# gives $\mathrm{NIE} = a\,b$ and $\mathrm{NDE} = c'$ (the "product of
# coefficients").
#
# **What this cell does.** Simulates methylation exposure $A$ acting on
# expression $Y$ directly ($c' = 1$) and through cell composition $M$ ($a = 0.8$,
# $b = 1.5$, so NIE = 1.2, TE = 2.2); estimates each piece by two regressions.
# **Output:** a stacked bar figure.

# %%
A5 = rng.binomial(1, 0.5, n); M5 = 0.8 * A5 + rng.normal(size=n); Y5 = 1.0 * A5 + 1.5 * M5 + rng.normal(size=n)
a_hat = sm.OLS(M5, sm.add_constant(A5)).fit().params[1]
c_hat, b_hat = sm.OLS(Y5, sm.add_constant(np.column_stack([A5, M5]))).fit().params[1:]
te_hat = sm.OLS(Y5, sm.add_constant(A5)).fit().params[1]
fig, ax = plt.subplots(figsize=(5.5, 3.6))
for i, (nde, nie, lab) in enumerate([(1.0, 1.2, "truth"), (c_hat, a_hat * b_hat, "estimated")]):
    ax.bar(i, nde, color=COLORS["blue"], label="NDE (direct)" if i == 0 else None)
    ax.bar(i, nie, bottom=nde, color=COLORS["orange"], label="NIE (through M)" if i == 0 else None)
ax.plot([-0.4, 1.4], [te_hat] * 2, "k--", label=f"TE from Y ~ A = {te_hat:.2f}")
ax.set_xticks([0, 1], ["truth", "estimated"]); ax.set_ylabel("effect on Y"); ax.set_ylim(0, 3.2)
ax.legend(fontsize=8, loc="upper left"); ax.set_title("TE = NDE + NIE (32.6)")
show(fig, "mediation")
print(f"a = {a_hat:.2f}, b = {b_hat:.2f}, NIE = ab = {a_hat * b_hat:.2f}, NDE = {c_hat:.2f}, sum = {a_hat * b_hat + c_hat:.2f}")

# %% [markdown]
# **What you see.** The two pieces stack up to the total effect from $Y \sim A$.
# This decomposition is causal only if there is no unmeasured confounding of
# $A$-$Y$, $A$-$M$ **and** $M$-$Y$, a strong assumption in omics.
#
# ## 6. Sensitivity to unmeasured confounding: the E-value
#
# The E-value (eq. (32.8)) is the minimum risk ratio that an unmeasured
# confounder would need with both exposure and outcome to explain away an
# observed risk ratio $\mathrm{RR} > 1$:
#
# $$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$$
#
# For a protective $\mathrm{RR} < 1$, use $1/\mathrm{RR}$ first.
#
# **What this cell does.** Plots the E-value against the observed RR.
# **Output:** a figure.

# %%
rr = np.linspace(1, 5, 200); ev = rr + np.sqrt(rr * (rr - 1))
fig, ax = plt.subplots(figsize=(5.5, 3.6))
ax.plot(rr, ev, color=COLORS["purple"], lw=2); ax.plot(rr, rr, ":", color=COLORS["grey"], label="E-value = RR")
ax.plot(2, 2 + np.sqrt(2), "o", color=COLORS["red"]); ax.annotate("RR 2 -> E-value 3.41", (2, 3.41), (2.4, 2.3), arrowprops=dict(arrowstyle="->"))
ax.set_xlabel("observed risk ratio"); ax.set_ylabel("E-value (32.8)"); ax.legend(fontsize=8)
ax.set_title("A confounder must be stronger than the effect itself")
show(fig, "evalue")

# %% [markdown]
# **What you see.** The E-value always exceeds the RR: explaining away an
# RR of 2 needs a confounder associated with both exposure and outcome by a
# risk ratio of at least 3.41.
#
# # Problems
#
# ## Problem 1: E-values
#
# **Your task.** Compute the E-value for an observed RR of 2 and for a
# protective RR of 0.5.
#
# **What you should see.** Both 3.41.

# %%
with exercise():
    def e_value(RR):
        RR = RR if RR >= 1 else 1 / RR           # protective effects: invert first
        return RR + np.sqrt(RR * (___ - 1))
    print(f"E-value(2) = {e_value(2):.2f};  E-value(0.5) = {e_value(0.5):.2f}")
## SOLUTION (uncomment to check)
# def e_value(RR):
#     RR = RR if RR >= 1 else 1 / RR           # protective effects: invert first
#     return RR + np.sqrt(RR * (RR - 1))
# print(f"E-value(2) = {e_value(2):.2f};  E-value(0.5) = {e_value(0.5):.2f}")

# %% [markdown]
# **Explanation.** A halving of risk is as hard to explain away as a doubling.
#
# ## Problem 2: IPTW by hand
#
# **Your task.** Six patients with treatment $A$, fitted propensity $\hat e$ and
# outcome $Y$ are below. Compute the weights $w_i$ and the IPTW estimate
# (eq. (32.4)).
#
# **What you should see.** Weights 5, 2, 2, 5, 1.25, 1.25 and ATE = 3.375.

# %%
A6 = np.array([1, 1, 0, 0, 1, 0]); e6 = np.array([0.2, 0.5, 0.5, 0.8, 0.8, 0.2]); Y6 = np.array([5, 4, 2, 3, 6, 1])
with exercise():
    w6 = A6 / e6 + (1 - A6) / (1 - ___)
    print("weights:", w6)
    check(np.mean(w6 * (2 * A6 - 1) * Y6), 3.375, what="IPTW ATE")
## SOLUTION (uncomment to check)
# w6 = A6 / e6 + (1 - A6) / (1 - e6)
# print("weights:", w6)
# check(np.mean(w6 * (2 * A6 - 1) * Y6), 3.375, what="IPTW ATE")

# %% [markdown]
# **Explanation.** A treated patient with $\hat e = 0.2$ is unusual for its
# covariates, so it stands in for five similar patients; a control with
# $\hat e = 0.8$ likewise counts five times.
#
# ## Problem 3: Is age balanced?
#
# **Your task.** Using the section 3 data, compute the unweighted SMD of age by
# hand from the two group means and variances, and compare with `smd(age, A)`.
#
# **What you should see.** The same number (about 0.75): age is badly imbalanced
# before weighting.

# %%
with exercise():
    m_t, m_c = age[A == 1].mean(), age[A == 0].mean()
    v_t, v_c = age[A == 1].var(), age[A == 0].var()
    my_smd = (m_t - m_c) / np.sqrt((v_t + ___) / 2)
    check(my_smd, smd(age, A), what="SMD of age")
## SOLUTION (uncomment to check)
# m_t, m_c = age[A == 1].mean(), age[A == 0].mean()
# v_t, v_c = age[A == 1].var(), age[A == 0].var()
# my_smd = (m_t - m_c) / np.sqrt((v_t + v_c) / 2)
# check(my_smd, smd(age, A), what="SMD of age")

# %% [markdown]
# **Explanation.** An SMD of 0.75 means the treated are three quarters of a
# [standard deviation](../../../glossary.md#standard-deviation) older on average: far above the 0.1 target. The SMD, unlike a
# p-value, does not change with the sample size.
#
# ## What to take away
#
# 1. Draw the causal diagram first; it decides what to adjust for.
# 2. Adjust for confounders; not for mediators (if you want the total effect);
#    never for colliders, and beware of selecting samples on one.
# 3. Standardisation, IPTW and AIPW estimate the same ATE under different
#    modelling assumptions; AIPW is doubly robust.
# 4. Check overlap and balance (SMD < 0.1), not p-values.
# 5. Report an E-value for sensitivity to unmeasured confounding.
#
# **Next:** [Module 33](33_bayesian_and_shrinkage.ipynb).
