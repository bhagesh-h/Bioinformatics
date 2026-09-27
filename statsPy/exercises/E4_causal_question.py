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
# # Exercise 4: Answer a causal question from observational data
#
# **Curriculum link:** `stats.md` -> Topics 11, 15, 32, 34
# ([Topic 32](../../../stats.md#topic-32-causal-inference-for-observational-bioinformatics))
# **Core modules used:** 11, 32, 34, 28b
#
# **Next:** back to the [curriculum overview](../../../README.md), or revisit any module.
#
# **Where this fits.** E4 answers a causal question from observational data
# with the tools of Module 32, and ends the course.
#
# ## The brief
#
# A registry of 4,000 patients: some received drug A, the rest did not. Does
# drug A raise the follow-up biomarker? For each patient you have baseline
# `severity`, baseline `biomarker_0`, `age`, `treated`, a post-treatment
# `toxicity` flag, and the outcome `biomarker_1`.
#
# The temptation is to regress the outcome on everything available. Which
# variables to adjust for is a **causal** decision, and one of these variables
# will make the answer worse.
#
# ## Setup: the data
#
# **What this cell does.** Simulates the registry. Sicker patients are more
# likely to be treated and have worse outcomes ([confounding](../../../glossary.md#confounder) by indication);
# toxicity is caused by the drug **and** by an unmeasured frailty that also
# lowers the outcome (so toxicity is a [collider](../../../glossary.md#collider)). The true effect of the drug
# is +1.0. Plots severity by treatment group. **Output:** a figure.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("E4_causal_question")
rng = np.random.default_rng(404)
n = 4000
severity = rng.normal(0, 1, n); age = rng.normal(60, 10, n); frailty = rng.normal(0, 1, n)
biomarker_0 = 5 - 0.8 * severity + rng.normal(0, 1, n)
treated = rng.binomial(1, 1 / (1 + np.exp(-(-0.3 + 1.5 * severity + 0.02 * (age - 60)))))
toxicity = rng.binomial(1, 1 / (1 + np.exp(-(-1.5 + 1.5 * treated + 1.5 * frailty))))
biomarker_1 = biomarker_0 + 1.0 * treated - 1.5 * severity - 0.02 * (age - 60) - 1.0 * frailty + rng.normal(0, 1, n)
fig, ax = plt.subplots(figsize=(6, 3.4))
b = np.linspace(-4, 4, 41)
ax.hist(severity[treated == 0], b, alpha=0.6, color=COLORS["blue"], label="untreated"); ax.hist(severity[treated == 1], b, alpha=0.6, color=COLORS["red"], label="treated")
ax.set_xlabel("baseline severity"); ax.set_ylabel("patients"); ax.legend(fontsize=8); ax.set_title("Sicker patients get the drug")
show(fig, "severity_by_treatment")

# %% [markdown]
# ## Q1: The naive answer
#
# **Your task.** Compute the difference in mean outcome, treated minus
# untreated.
#
# **What you should see.** A negative number: the drug looks harmful, because
# treated patients were sicker. The truth is +1.0.

# %%
with exercise():
    naive = biomarker_1[treated == 1].mean() - biomarker_1[treated == ___].mean()
    print(f"naive difference = {naive:.2f}")
## SOLUTION (uncomment to check)
# naive = biomarker_1[treated == 1].mean() - biomarker_1[treated == 0].mean()
# print(f"naive difference = {naive:.2f}")

# %% [markdown]
# **Explanation.** Confounding by indication. With 4,000 patients the wrong
# answer is precise: precision is not accuracy.
#
# ## Q2: Adjust for the confounders (and only them)
#
# **What this cell does.** Fits the outcome regression with the baseline
# confounders, and an IPTW estimate from a propensity model (Module 32).
# **Output:** a table.

# %%
Zc = sm.add_constant(np.column_stack([severity, age, biomarker_0]))
reg = sm.OLS(biomarker_1, np.column_stack([Zc, treated])).fit().params[-1]
e_hat = sm.GLM(treated, Zc, family=sm.families.Binomial()).fit().predict()
w = treated / e_hat + (1 - treated) / (1 - e_hat)
iptw = np.mean(w * (2 * treated - 1) * biomarker_1)
show_table(pd.DataFrame({"estimate": {"regression on baseline confounders": reg, "IPTW (32.4)": iptw}}))

# %% [markdown]
# **Your task.** Check balance: the standardised mean difference of severity
# (Module 32, section 4) before and after weighting.
#
# **What you should see.** Large before (well above 0.1), near 0 after.

# %%
with exercise():
    def smd(z, wt):
        m1, m0 = np.average(z[treated == 1], weights=wt[treated == 1]), np.average(z[treated == 0], weights=wt[treated == 0])
        v1 = np.average((z[treated == 1] - m1) ** 2, weights=wt[treated == 1]); v0 = np.average((z[treated == 0] - m0) ** 2, weights=wt[treated == 0])
        return (m1 - m0) / np.sqrt((v1 + v0) / 2)
    print(f"SMD of severity: before {smd(severity, np.ones(n)):.2f}, after weighting {smd(severity, ___):.2f}")
## SOLUTION (uncomment to check)
# def smd(z, wt):
#     m1, m0 = np.average(z[treated == 1], weights=wt[treated == 1]), np.average(z[treated == 0], weights=wt[treated == 0])
#     v1 = np.average((z[treated == 1] - m1) ** 2, weights=wt[treated == 1]); v0 = np.average((z[treated == 0] - m0) ** 2, weights=wt[treated == 0])
#     return (m1 - m0) / np.sqrt((v1 + v0) / 2)
# print(f"SMD of severity: before {smd(severity, np.ones(n)):.2f}, after weighting {smd(severity, w):.2f}")

# %% [markdown]
# **Explanation.** Both [estimators](../../../glossary.md#estimator) are close to +1.0 because both rest on the
# same assumption: all confounders are measured and correctly modelled.
#
# ## Q3: What adjusting for toxicity does
#
# **What this cell does.** Compares the estimates from four models, including
# one that also adjusts for the post-treatment toxicity flag. **Output:** a
# figure.

# %%
est = {"naive": biomarker_1[treated == 1].mean() - biomarker_1[treated == 0].mean(),
       "baseline confounders": reg, "IPTW": iptw,
       "confounders + toxicity": sm.OLS(biomarker_1, np.column_stack([Zc, treated, toxicity])).fit().params[-2]}
fig, ax = plt.subplots(figsize=(6.5, 3.2))
ax.barh(list(est), list(est.values()), color=[COLORS["red"], COLORS["blue"], COLORS["blue"], COLORS["orange"]])
ax.axvline(1.0, ls="--", color="black"); ax.axvline(0, color="black", lw=0.6); ax.invert_yaxis(); ax.set_xlabel("estimated effect of drug A (truth 1.0)")
ax.set_title("Adjusting for a post-treatment collider biases the answer")
show(fig, "estimates")

# %% [markdown]
# **Your task.** How far from the truth is the model with toxicity, compared
# with the baseline-confounder model?
#
# **What you should see.** The toxicity model is off by several tenths; the
# baseline model by a few hundredths.

# %%
with exercise():
    print(f"bias with toxicity: {est['confounders + toxicity'] - 1.0:+.2f};  bias without: {est['baseline confounders'] - ___:+.2f}")
## SOLUTION (uncomment to check)
# print(f"bias with toxicity: {est['confounders + toxicity'] - 1.0:+.2f};  bias without: {est['baseline confounders'] - 1.0:+.2f}")

# %% [markdown]
# **Explanation.** Toxicity is caused by the drug and by frailty, which also
# lowers the outcome. Conditioning on toxicity makes treatment and frailty
# associated among patients with the same toxicity status (a collider,
# Module 32), so the drug's coefficient absorbs part of frailty's effect.
# Never adjust for variables measured after treatment that the treatment
# affects.
#
# ## Q4: How robust is the answer to an unmeasured confounder?
#
# The [E-value](../../../glossary.md#e-value-sensitivity-analysis) (eq. (32.8)) is for risk ratios; for a continuous outcome a
# common approximation converts the standardised effect $d$ (effect divided by
# the outcome SD) to a risk ratio $\mathrm{RR} \approx e^{0.91 d}$.
#
# **Your task.** Compute $d$ for the baseline estimate, the approximate RR, and
# the E-value $\mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$.
#
# **What you should see.** $d$ roughly 0.4-0.5, RR about 1.5, E-value about
# 2.3: an unmeasured confounder would need risk ratios above about 2 with both
# treatment and outcome to explain the effect away.

# %%
with exercise():
    d_std = est["baseline confounders"] / np.std(biomarker_1)
    RR = np.exp(0.91 * d_std)
    print(f"d = {d_std:.2f};  RR = {RR:.2f};  E-value = {RR + np.sqrt(RR * (RR - ___)):.2f}")
## SOLUTION (uncomment to check)
# d_std = est["baseline confounders"] / np.std(biomarker_1)
# RR = np.exp(0.91 * d_std)
# print(f"d = {d_std:.2f};  RR = {RR:.2f};  E-value = {RR + np.sqrt(RR * (RR - 1)):.2f}")

# %% [markdown]
# **Explanation.** Frailty here is unmeasured but does not confound the
# treatment decision, so the baseline analysis is valid; in a real registry you
# cannot know that, which is why the E-value is reported.
#
# ## Debrief
#
# 1. The naive comparison had the wrong sign (confounding by indication).
# 2. Adjusting for baseline confounders, by regression or IPTW, recovered the
#    true +1.0, with balance checked by SMD.
# 3. Adding a post-treatment variable (toxicity) [biased](../../../glossary.md#bias) the estimate.
# 4. The conclusion depends on "no unmeasured confounding"; the E-value says
#    how strong a violation would need to be.
#
# **Next:** back to the [curriculum overview](../../../README.md).
