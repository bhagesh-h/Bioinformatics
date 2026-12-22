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
# **Core modules used:** 11, 32
#
# **Reading order:** step 41 of 72, about 30 minutes.
# **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.ipynb).
#
# **Where this fits.** C4 answers a causal question from observational data
# with the tools of Module 32, and ends by
# asking how strong a hidden confounder would have to be.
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
# likely to be treated and have worse outcomes ([confounding](../../../docs/terms/confounder.md) by indication);
# toxicity is caused by the drug **and** by an unmeasured frailty that also
# lowers the outcome (so toxicity is a [collider](../../../docs/terms/collider.md)). The true effect of the drug
# is +1.0. Plots severity by treatment group. **Output:** a figure.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("C4_causal_question")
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
# ## Step 1: The naive answer
#
# **Goal.** Compute the difference in mean outcome, treated minus
# untreated.

# %%
naive = biomarker_1[treated == 1].mean() - biomarker_1[treated == 0].mean()
print(f"naive difference = {naive:.2f}")

# %% [markdown]
# **What you see.** A negative number: the drug looks harmful, because
# treated patients were sicker. The truth is +1.0.
#
# **Why.** Confounding by indication. With 4,000 patients the wrong
# answer is precise: precision is not accuracy.
#
# ## Step 2: Adjust for the confounders (and only them)
#
# **What this cell does.** Fits the outcome regression with the baseline
# confounders, and an IPTW estimate from a propensity model (Module 32).
# **Output:** a table and the largest weight.

# %%
Zc = sm.add_constant(np.column_stack([severity, age, biomarker_0]))
reg = sm.OLS(biomarker_1, np.column_stack([Zc, treated])).fit().params[-1]
e_hat = sm.GLM(treated, Zc, family=sm.families.Binomial()).fit().predict()
w = treated / e_hat + (1 - treated) / (1 - e_hat)
iptw = np.mean(w * (2 * treated - 1) * biomarker_1)
show_table(pd.DataFrame({"estimate": {"regression on baseline confounders": reg, "IPTW (32.4)": iptw}}))
print(f"largest weight {w.max():.0f}; half of the patients have a weight below {np.median(w):.1f}")

# %% [markdown]
# **Goal.** Check balance: the standardised mean difference of severity
# (Module 32, section 6) before and after weighting.

# %%
def smd(z, wt):
    m1, m0 = np.average(z[treated == 1], weights=wt[treated == 1]), np.average(z[treated == 0], weights=wt[treated == 0])
    v1 = np.average((z[treated == 1] - m1) ** 2, weights=wt[treated == 1]); v0 = np.average((z[treated == 0] - m0) ** 2, weights=wt[treated == 0])
    return (m1 - m0) / np.sqrt((v1 + v0) / 2)
print(f"SMD of severity: before {smd(severity, np.ones(n)):.2f}, after weighting {smd(severity, w):.2f}")

# %% [markdown]
# **What you see.** Large before (well above 0.1), much smaller after. Austin
# and Stuart (2015) advise making this check every time; in the last year of
# their review most studies did not report it.
#
# The regression is close to +1.0. The IPTW estimate can be further off,
# because a few very sick patients stayed untreated by chance (or healthy ones
# were treated) and their weights are huge.
#
# **What this cell does.** Repeats the whole study 100 times and draws both
# estimates. **Output:** a figure.

# %%
def one_registry():
    """Regression and IPTW estimates from one new simulated registry."""
    sev, ag = rng.normal(0, 1, n), rng.normal(60, 10, n)
    b0 = 5 - 0.8 * sev + rng.normal(0, 1, n)
    trt = rng.binomial(1, 1 / (1 + np.exp(-(-0.3 + 1.5 * sev + 0.02 * (ag - 60)))))
    b1 = b0 + 1.0 * trt - 1.5 * sev - 0.02 * (ag - 60) - rng.normal(0, 1, n) + rng.normal(0, 1, n)
    Zr = sm.add_constant(np.column_stack([sev, ag, b0]))
    e = sm.GLM(trt, Zr, family=sm.families.Binomial()).fit().predict()
    return sm.OLS(b1, np.column_stack([Zr, trt])).fit().params[-1], np.mean((trt / e - (1 - trt) / (1 - e)) * b1)
reg_r, iptw_r = np.array([one_registry() for _ in range(100)]).T
print(f"mean and SD over 100 repeats: regression {reg_r.mean():.2f} ({reg_r.std():.2f}), IPTW {iptw_r.mean():.2f} ({iptw_r.std():.2f})")
fig, ax = plt.subplots(figsize=(6.5, 3))
for y0, v, col, lab in [(1, reg_r, "blue", "regression"), (0, iptw_r, "orange", "IPTW")]:
    ax.scatter(v, y0 + rng.uniform(-0.2, 0.2, 100), s=12, alpha=0.6, color=COLORS[col], label=lab)
ax.axvline(1.0, ls="--", color="black"); ax.set_yticks([0, 1], ["IPTW", "regression"]); ax.set_xlabel("estimated effect (truth 1.0), one dot per study")
ax.set_title("Same target, different precision")
show(fig, "regression_vs_iptw")

# %% [markdown]
# **What you see.** Both [estimators](../../../docs/terms/estimator.md) centre on +1.0, because both rest on the
# same assumption: all confounders are measured and correctly modelled. But
# IPTW spreads several times wider. One IPTW estimate that misses 1.0 is
# therefore no surprise.
#
# **Why.** A patient with weight 50 counts as 50 patients. Cole and Hernan
# (2008) describe the trade: cutting off extreme weights makes the estimate
# steadier but lets some confounding back in.
#
# ## Step 3: What adjusting for toxicity does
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
# **Goal.** How far from the truth is the model with toxicity, compared
# with the baseline-confounder model?

# %%
print(f"bias with toxicity: {est['confounders + toxicity'] - 1.0:+.2f};  bias without: {est['baseline confounders'] - 1.0:+.2f}")

# %% [markdown]
# **What you see.** The toxicity model is off by several tenths; the
# baseline model by less than one tenth.
#
# **Why.** Toxicity is caused by the drug and by frailty, which also
# lowers the outcome. Conditioning on toxicity makes treatment and frailty
# associated among patients with the same toxicity status (a collider,
# Module 32), so the drug's coefficient absorbs part of frailty's effect.
# Never adjust for variables measured after treatment that the treatment
# affects.
#
# ## Step 4: How robust is the answer to an unmeasured confounder?
#
# The [E-value](../../../docs/terms/e-value-sensitivity-analysis.md) (eq. (32.8)) is for risk ratios; for a continuous outcome a
# common approximation converts the standardised effect $d$ (effect divided by
# the outcome SD) to a risk ratio $\mathrm{RR} \approx e^{0.91 d}$ (VanderWeele and
# Ding 2017).
#
# **Goal.** Compute $d$ for the baseline estimate, the approximate RR, and
# the E-value $\mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$.

# %%
d_std = est["baseline confounders"] / np.std(biomarker_1)
RR = np.exp(0.91 * d_std)
print(f"d = {d_std:.2f};  RR = {RR:.2f};  E-value = {RR + np.sqrt(RR * (RR - 1)):.2f}")

# %% [markdown]
# **What you see.** $d$ is about 0.4, RR about 1.4 and the E-value about 2.2.
# An unmeasured confounder would need a risk ratio of about 2.2 with both
# treatment and outcome to explain the effect away.
#
# **Why.** Frailty here is unmeasured but does not confound the
# treatment decision, so the baseline analysis is valid; in a real registry you
# cannot know that, which is why the E-value is reported.
#
# ## Debrief
#
# 1. The naive comparison had the wrong sign (confounding by indication).
# 2. Adjusting for baseline confounders recovered the true +1.0. Regression and
#    IPTW are both right on average; IPTW is less precise when some weights are
#    very large. Balance was checked by SMD.
# 3. Adding a post-treatment variable (toxicity) [biased](../../../docs/terms/bias.md) the estimate.
# 4. The conclusion depends on "no unmeasured confounding"; the E-value says
#    how strong a violation would need to be.
#
# ## Sources
#
# - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
# - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
# - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
#
# **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.ipynb).
