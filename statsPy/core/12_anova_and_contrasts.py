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
# # Module 12: ANOVA, factorial designs, and contrasts
#
# **Curriculum link:** `stats.md` -> Topic 12, equations (12.1)-(12.7)
# ([Topic 12](../../../stats.md#topic-12-anova-factorial-designs-and-contrasts))
# **Assumes:** `11`, `08`.
#
# **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the sum-of-squares decomposition and the F test, eqs. (12.1)-(12.2) | `anova_lm` |
# | [contrasts](../../../glossary.md#contrast), eq. (12.3) | a weight vector times group means |
# | coding schemes: treatment vs sum-to-zero | `C(g, Sum)` |
# | factorial designs and [interaction](../../../glossary.md#interaction), eqs. (12.4)-(12.5b) | `a * b` in a formula |
# | $\omega^2$ and Tukey's HSD, eqs. (12.6)-(12.7) | `pairwise_tukeyhsd` |
#
# **Where this fits.** [ANOVA](../../../glossary.md#anova) and contrasts are [linear models](../../../glossary.md#linear-regression) (Module 11) with
# categorical predictors: several groups, factorial designs and the specific
# comparisons biologists want. Module 13 extends linear models to counts and
# yes/no outcomes.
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
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.multicomp import pairwise_tukeyhsd

OUT = setup("12_anova_and_contrasts")
rng = np.random.default_rng(12)

# %% [markdown]
# ## 1. The sum-of-squares decomposition and the F test
#
# With $k$ groups of size $n_j$ and $N = \sum n_j$ (eqs. (12.1)-(12.2)):
#
# $$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}} = \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}, \qquad F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}$$
#
# where $y_{ij}$ is observation $i$ in group $j$, $\bar y_j$ the group mean and
# $\bar y_{\cdot\cdot}$ the grand mean.
#
# **What this cell does.** Four doses with 6 mice each; computes the three sums
# of squares by hand, the F statistic, and compares with the library ANOVA table.
# **Output:** tables and a figure.

# %%
doses = ["control", "low", "mid", "high"]; mu = [10, 10.5, 11.5, 12]
d = pd.DataFrame({"dose": np.repeat(doses, 6), "y": np.concatenate([rng.normal(m, 1.2, 6) for m in mu])})
gm = d.y.mean(); means = d.groupby("dose").y.transform("mean")
ss_b = ((means - gm) ** 2).sum(); ss_w = ((d.y - means) ** 2).sum(); ss_t = ((d.y - gm) ** 2).sum()
F = (ss_b / 3) / (ss_w / 20)
show_table(pd.DataFrame({"SS": ["between", "within", "total", "between + within"], "value": [ss_b, ss_w, ss_t, ss_b + ss_w]}))
print(f"F = {F:.3f}, p = {st.f.sf(F, 3, 20):.4f}")
print(anova_lm(smf.ols("y ~ C(dose)", d).fit()))
fig, ax = plt.subplots()
for i, g in enumerate(doses):
    yy = d.y[d.dose == g]
    ax.scatter(np.full(6, i) + rng.uniform(-0.1, 0.1, 6), yy, color=COLORS["blue"], s=18)
    ax.plot([i - 0.3, i + 0.3], [yy.mean()] * 2, color=COLORS["red"], lw=2)
ax.axhline(gm, color="black", ls="--", label="grand mean"); ax.set_xticks(range(4), doses); ax.legend()
ax.set_ylabel("response"); ax.set_title("Between: red bars vs dashed line. Within: dots vs red bars")
show(fig, "anova")

# %% [markdown]
# **What you see.** Between + within = total exactly, and the hand-made F matches
# the table. The F test asks only "are the means all equal?"; the scientific
# questions come next.
#
# ## 2. Contrasts
#
# (eq. (12.3)):
#
# $$L = \sum_{j} c_j \mu_j,\ \sum_j c_j = 0; \qquad \hat L = \sum_j c_j \bar y_j, \quad \widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}$$
#
# where $c_j$ are weights chosen to ask one question and
# $\hat\sigma^2 = \mathrm{SS}_{\text{within}}/(N - k)$; then
# $t = \hat L / \mathrm{SE}(\hat L) \sim t_{N-k}$.
#
# **What this cell does.** Tests three contrasts: high vs control, any dose vs
# control, and a linear trend. **Output:** a table.

# %%
gmeans = d.groupby("dose").y.mean().reindex(doses).values; s2 = ss_w / 20
rows = []
for name, c in [("high vs control", [-1, 0, 0, 1]), ("treated vs control", [-1, 1/3, 1/3, 1/3]), ("linear trend", [-3, -1, 1, 3])]:
    c = np.array(c); L = c @ gmeans; se = np.sqrt(s2 * np.sum(c ** 2) / 6); t = L / se
    rows.append({"contrast": name, "weights": str(np.round(c, 2)), "L": L, "SE": se, "t": t, "p": 2 * st.t.sf(abs(t), 20)})
show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Each contrast answers one precise question with its own
# estimate and [p-value](../../../glossary.md#p-value). With ordered doses the trend contrast uses all groups and
# is typically the most powerful single question.
#
# %% [markdown]
# **What this cell does.** Plots the four group means with their standard
# errors and, below, the weights of each contrast. **Output:** a two-panel
# figure.

# %%
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.5, 5), sharex=True, gridspec_kw={"height_ratios": [2, 1.4]})
ax1.errorbar(range(4), gmeans, yerr=np.sqrt(s2 / 6), fmt="o", color=COLORS["blue"], capsize=4); ax1.set_ylabel("group mean")
for k, (name, c) in enumerate([("high vs control", [-1, 0, 0, 1]), ("treated vs control", [-1, 1/3, 1/3, 1/3]), ("linear trend", [-3, -1, 1, 3])]):
    ax2.bar(np.arange(4) + (k - 1) * 0.25, np.array(c) / np.max(np.abs(c)), 0.25, color=COLORS[["red", "orange", "purple"][k]], label=name)
ax2.axhline(0, color="black", lw=0.6); ax2.set_ylabel("weight (scaled)"); ax2.set_xticks(range(4), doses); ax2.legend(fontsize=7, ncol=3)
show(fig, "contrasts")

# %% [markdown]
# **What you see.** A contrast is a weighted sum of the group means with
# weights adding to zero: the weights say exactly which comparison is being
# tested (one group against another, one against the average of three, or a
# steady trend).
#
# ## 3. Coding schemes change meaning, not fit
#
# With treatment coding $\beta_0$ is the reference group's mean and $\beta_j$ the
# difference from it; with sum-to-zero coding $\beta_0$ is the unweighted grand
# mean and $\beta_j$ the deviation of group $j$ from it.
#
# **What this cell does.** Fits both codings and compares coefficients and
# fitted values. **Output:** a table.

# %%
f_tr = smf.ols("y ~ C(dose, Treatment('control'))", d).fit(); f_sum = smf.ols("y ~ C(dose, Sum)", d).fit()
print("treatment coding:", np.round(f_tr.params.values, 3))
print("sum coding:      ", np.round(f_sum.params.values, 3))
print("same fitted values:", np.allclose(f_tr.fittedvalues, f_sum.fittedvalues))

# %% [markdown]
# **What you see.** Different coefficients, identical fits. Always say which
# coding produced a reported coefficient.
#
# %% [markdown]
# **What this cell does.** Plots the coefficients of the two codings side by
# side, and the group means each model predicts. **Output:** a two-panel
# figure.

# %%
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.4))
xp = np.arange(4)
ax1.bar(xp - 0.2, f_tr.params.values, 0.4, color=COLORS["blue"], label="treatment coding"); ax1.bar(xp + 0.2, f_sum.params.values, 0.4, color=COLORS["orange"], label="sum coding")
ax1.set_xticks(xp, ["b0", "b1", "b2", "b3"]); ax1.set_ylabel("coefficient"); ax1.legend(fontsize=8); ax1.set_title("Different coefficients")
pred_tr = [f_tr.fittedvalues[d.dose == k].iloc[0] for k in doses]; pred_sum = [f_sum.fittedvalues[d.dose == k].iloc[0] for k in doses]
ax2.plot(range(4), pred_tr, "o", color=COLORS["blue"], ms=10); ax2.plot(range(4), pred_sum, "x", color=COLORS["orange"], ms=10, mew=2)
ax2.set_xticks(range(4), doses); ax2.set_ylabel("predicted group mean"); ax2.set_title("Identical fitted values")
show(fig, "coding")

# %% [markdown]
# **What you see.** The codings give different coefficients because they
# answer different questions (difference from control versus difference from
# the grand mean), yet predict exactly the same group means.
#
# ## 4. Factorial designs and interaction
#
# (eqs. (12.4)-(12.5)):
#
# $$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}, \qquad (\alpha\beta) \text{ captures } \big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big)$$
#
# where $\alpha_i$ is the effect of level $i$ of factor A ([genotype](../../../glossary.md#genotype)), $\beta_j$
# of level $j$ of factor B (drug), and $(\alpha\beta)_{ij}$ the interaction: how
# much the drug effect differs between genotypes.
#
# **What this cell does.** Simulates a 2 x 2 design where the drug works only in
# wild type, fits the model with interaction, and draws the interaction plot.

# %%
fd = pd.DataFrame([(g, t) for g in ["WT", "KO"] for t in ["placebo", "drug"] for _ in range(8)], columns=["genotype", "treat"])
fd["y"] = 10 + 2 * ((fd.genotype == "WT") & (fd.treat == "drug")) + rng.normal(0, 1, len(fd))
fi = smf.ols("y ~ genotype * treat", fd).fit()
print(anova_lm(fi, typ=2))
cm = fd.groupby(["genotype", "treat"]).y.mean().unstack()[["placebo", "drug"]]
print("difference of differences:", round((cm.loc["WT", "drug"] - cm.loc["WT", "placebo"]) - (cm.loc["KO", "drug"] - cm.loc["KO", "placebo"]), 3))
fig, ax = plt.subplots(figsize=(6, 3.5))
for g, c in [("WT", "blue"), ("KO", "red")]:
    ax.plot([0, 1], cm.loc[g], "o-", color=COLORS[c], label=g, lw=2)
ax.set_xticks([0, 1], ["placebo", "drug"]); ax.set_ylabel("mean response"); ax.legend()
ax.set_title("Non-parallel lines = interaction")
show(fig, "interaction")

# %% [markdown]
# **What you see.** The drug raises wild type by about 2 and knockouts by about
# 0: a difference of differences of about 2, and a significant interaction. With
# an interaction, the "main effect of drug" (about 1) is an average that
# describes neither genotype: report the simple effects.
#
# ## 5. Effect size and all-pairs comparisons
#
# (eqs. (12.6)-(12.7)):
#
# $$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}}{\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}, \qquad \bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\,\hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}$$
#
# where $\mathrm{MS}_{\text{within}} = \mathrm{SS}_{\text{within}}/(N-k)$, $\eta^2 =
# \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$ is the [biased](../../../glossary.md#bias) version,
# and $q$ is the studentised range [quantile](../../../glossary.md#quantile) used by Tukey's HSD.
#
# **What this cell does.** Computes $\eta^2$ and $\omega^2$, and all six pairwise
# comparisons with Tukey's HSD. **Output:** numbers and a table.

# %%
ms_w = ss_w / 20
print(f"eta^2 = {ss_b / ss_t:.3f};  omega^2 = {(ss_b - 3 * ms_w) / (ss_t + ms_w):.3f}")
print(pairwise_tukeyhsd(d.y, d.dose))

# %% [markdown]
# **What you see.** $\omega^2 < \eta^2$ (the correction removes chance
# between-group variation). Tukey's intervals are wider than unadjusted ones
# because they cover all six comparisons at once.
#
# %% [markdown]
# **What this cell does.** Draws Tukey's simultaneous 95% intervals for all
# pairwise differences between doses. **Output:** a figure.

# %%
tk = pairwise_tukeyhsd(d.y, d.dose)
res_tk = pd.DataFrame(tk._results_table.data[1:], columns=tk._results_table.data[0])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
labs = res_tk.group1 + " vs " + res_tk.group2; yy = np.arange(len(res_tk))
ax.errorbar(res_tk.meandiff.astype(float), yy, xerr=[res_tk.meandiff.astype(float) - res_tk.lower.astype(float), res_tk.upper.astype(float) - res_tk.meandiff.astype(float)],
            fmt="o", color=COLORS["blue"], capsize=3)
ax.axvline(0, color="black", lw=0.8); ax.set_yticks(yy, labs); ax.set_xlabel("difference in means (simultaneous 95% CI)")
ax.set_title("All pairwise comparisons, family-wise 95%")
show(fig, "tukey")

# %% [markdown]
# **What you see.** Intervals that cross 0 are pairs the data cannot tell
# apart. The intervals are wider than six separate t-intervals because they
# hold for all six comparisons at once.
#
# # Problems
#
# ## Problem 1: A contrast of your own
#
# **Your task.** Test "mid and high together vs control and low together" with
# weights $(-1/2, -1/2, 1/2, 1/2)$.
#
# **What you should see.** A positive $\hat L$ (about 1.5) with a small p-value.

# %%
with exercise():
    c = np.array([-0.5, -0.5, ___, 0.5])
    L = c @ gmeans; se = np.sqrt(s2 * np.sum(c ** 2) / ___)
    print(f"L = {L:.3f}, SE = {se:.3f}, p = {2 * st.t.sf(abs(L / se), 20):.4f}")
## SOLUTION (uncomment to check)
# c = np.array([-0.5, -0.5, 0.5, 0.5])
# L = c @ gmeans; se = np.sqrt(s2 * np.sum(c ** 2) / 6)
# print(f"L = {L:.3f}, SE = {se:.3f}, p = {2 * st.t.sf(abs(L / se), 20):.4f}")

# %% [markdown]
# **Explanation.** The weights sum to 0 and define exactly one question; the SE
# follows from eq. (12.3).
#
# ## Problem 2: F equals t squared
#
# **Your task.** With only the control and high groups, check that the ANOVA $F$
# equals the square of the pooled t statistic.
#
# **What you should see.** $t^2$ and $F$ equal to every printed decimal.

# %%
with exercise():
    two = d[(d.dose == "control") | (d.dose == ___)]
    t = st.ttest_ind(two.y[two.dose == "high"], two.y[two.dose == "control"]).statistic
    F2 = anova_lm(smf.ols("y ~ C(dose)", two).fit())["F"].iloc[0]
    print(f"t^2 = {t ** 2:.4f};  F = {F2:.4f}")
## SOLUTION (uncomment to check)
# two = d[(d.dose == "control") | (d.dose == "high")]
# t = st.ttest_ind(two.y[two.dose == "high"], two.y[two.dose == "control"]).statistic
# F2 = anova_lm(smf.ols("y ~ C(dose)", two).fit())["F"].iloc[0]
# print(f"t^2 = {t ** 2:.4f};  F = {F2:.4f}")

# %% [markdown]
# **Explanation.** With two groups ANOVA and the [t-test](../../../glossary.md#t-test) are the same linear
# model.
#
# ## What to take away
#
# 1. Total SS = between + within; F compares their mean squares.
# 2. Contrasts ask the scientific questions.
# 3. Coding changes coefficient meanings, never the fit.
# 4. Interaction = difference of differences; report simple effects when present.
# 5. Use $\omega^2$ and Tukey (or Holm) for [effect size](../../../glossary.md#effect-size) and multiplicity.
#
# **Next:** [Module 13](13_generalized_linear_models.ipynb).
