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
# **Curriculum link:** Topic 12, equations (12.1)-(12.8)
# ([Topic 12](../../../docs/topics/topic-12-anova-factorial-designs-and-contrasts.md))
# **Assumes:** `07`, `11`.
# **Reading order:** step 21 of 74, about 120 minutes.
#
# **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 11 fitted a [linear model](../../../docs/terms/linear-regression.md) with a continuous predictor (age) and a
# yes/no one (sex). Most experiments in biology compare *several* groups:
# four doses, three [genotypes](../../../docs/terms/genotype.md), five cell lines. A predictor with several
# categories is a **factor**, and the classic analysis of a factor is
# [ANOVA](../../../docs/terms/anova.md), the analysis of [variance](../../../docs/terms/variance.md). It is not a
# new method: it is Module 11's `LinearModel` with one 0/1 column per group.
#
# The overall ANOVA test only asks "are all the means equal?", which is
# rarely the question. So this module moves quickly to the questions
# biologists do ask: *does the high dose beat control? is there a trend with
# dose? does the drug work differently in the knockout?* These are
# [contrasts](../../../docs/terms/contrast.md) and [interactions](../../../docs/terms/interaction.md).
# We finish with an **estimation plot**, the modern way to show group
# comparisons: the data, and every difference with its uncertainty.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a factor as 0/1 columns; the sum-of-squares split and the F test, eqs. (12.1)-(12.2) | a function that builds the [design matrix](../../../docs/terms/design-matrix.md) for a factor |
# | contrasts: one precise question about the group means, eq. (12.3) | a contrast function for any linear model |
# | coding schemes: treatment, sum-to-zero, cell means | |
# | factorial designs and interaction, eqs. (12.4)-(12.5b) | an interaction plot |
# | [effect size](../../../docs/terms/effect-size.md) $\omega^2$ and Tukey's all-pairs intervals, eqs. (12.6)-(12.7) | `stats.studentized_range`; an estimation plot |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                                        # numpy: arrays, matrices, random numbers
import pandas as pd                                       # pandas: tables
import matplotlib.pyplot as plt                           # matplotlib: figures
from scipy import stats                                   # scipy.stats: distributions and tests
import statsmodels.formula.api as smf                     # statsmodels: reference model fits
from statsmodels.stats.anova import anova_lm              # statsmodels: reference ANOVA tables
from statsmodels.stats.multicomp import pairwise_tukeyhsd  # statsmodels: reference Tukey intervals
import course                                             # course helpers: course.show(), course.check()
from biostat import plots, models, estimation, describe   # course library

course.setup("12_anova_and_contrasts")
rng = np.random.default_rng(12)

# %% [markdown]
# ## 1. Several groups as a linear model
#
# Four doses of a drug, 8 mice each, and a measured response. To put a
# factor into a linear model, give it 0/1 columns: one says "this mouse got
# the low dose", the next "this mouse got the mid dose", and so on. With an
# intercept, one level is left out as the **reference** (here control): the
# intercept is then the control mean and every other coefficient is a
# difference from control. This is **treatment coding**. Two other codings
# answer other questions and are built by the same function; section 3
# compares them.

# %%
# Saved in the course library as biostat/models.py
def group_design(groups, levels=None, coding="treatment"):
    """Design matrix for one factor (a predictor with categories).

    groups  the group of each observation
    levels  the order of the groups; the first is the reference
    coding  "treatment": an intercept and a 0/1 column for every level but
            the first; coefficients are differences from the reference.
            "sum": an intercept (the unweighted grand mean) and +1/0/-1
            columns; coefficients are each level's deviation from it.
            "means": one 0/1 column per level and no intercept;
            coefficients are the group means.
    Returns the matrix and a name for each column.
    """
    groups = np.asarray(groups)
    levels = list(pd.unique(groups)) if levels is None else list(levels)
    indicator = np.column_stack([(groups == level).astype(float) for level in levels])
    ones = np.ones((len(groups), 1))
    if coding == "means":
        return indicator, [f"mean {level}" for level in levels]
    if coding == "treatment":
        return np.hstack([ones, indicator[:, 1:]]), ["intercept"] + [f"{level} - {levels[0]}" for level in levels[1:]]
    if coding == "sum":
        deviations = indicator[:, :-1] - indicator[:, [-1]]
        return np.hstack([ones, deviations]), ["grand mean"] + [f"{level} effect" for level in levels[:-1]]
    raise ValueError(f"unknown coding {coding!r}")

# %% [markdown]
# `pd.unique` lists the groups in the order they first appear;
# `np.hstack` puts matrices side by side. `indicator[:, [-1]]` keeps the
# last column as a column (a list of one index), so it can be subtracted
# from all the others.

# %%
doses = ["control", "low", "mid", "high"]
true_means = [10, 10.4, 11.3, 12]
dose = np.repeat(doses, 8)
response = np.concatenate([rng.normal(m, 1.0, 8) for m in true_means])

X, names = group_design(dose, doses)
model = models.LinearModel(X, response, names)
print("first rows of X (one per mouse):")
print(pd.DataFrame(X[[0, 8, 16, 24]], columns=names, index=["a control", "a low", "a mid", "a high"]))
course.show_table(model.table(), digits=3)

# %% [markdown]
# **What you see.** A control mouse has 0 in every dose column; a low-dose
# mouse has a 1 under "low - control", and so on. The intercept is the
# control mean and each coefficient the gap between a dose and control, with
# its own t test. The high and mid doses clearly differ from control.

# %% [markdown]
# ## 2. Splitting the variation: the F test
#
# Is there any difference among the four means at all? ANOVA answers by
# splitting the variation. Every response's distance from the grand mean is
# its group's distance from the grand mean plus its own distance from its
# group mean, and the squared distances add up the same way (eqs.
# (12.1)-(12.2)):
#
# $$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}} = \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}, \qquad F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}$$
#
# where $y_{ij}$ is mouse $i$ in group $j$, $\bar y_j$ the mean of group $j$
# with $n_j$ mice, $\bar y_{\cdot\cdot}$ the grand mean, $k$ the number of
# groups and $N$ the number of mice. Each sum of squares divided by its
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) is a **mean square**; $F$ compares the spread of the
# group means with the noise inside groups. If all true means are equal it
# follows the $F_{k-1,\,N-k}$ distribution. The effect size $\omega^2$
# (eq. (12.6)) is the share of the total variance due to the groups:
#
# $$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}} {\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}$$
#
# where $\mathrm{MS}_{\text{within}} = \mathrm{SS}_{\text{within}}/(N-k)$. The
# simpler $\eta^2 = \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$
# is [biased](../../../docs/terms/bias.md) upward, because group means differ a little even when the true
# means do not; $\omega^2$ subtracts most of that chance part (Lakens 2013).

# %%
# Saved in the course library as biostat/models.py
def one_way_anova(values, groups):
    """One-way ANOVA (eqs. (12.1)-(12.2), (12.6)): the sums of squares
    between and within groups, F, its p-value, eta^2 and omega^2."""
    table = pd.DataFrame({"y": np.asarray(values, dtype=float), "group": np.asarray(groups)})
    group_mean = table.groupby("group")["y"].transform("mean")
    grand_mean = table["y"].mean()
    k, n = table["group"].nunique(), len(table)
    ss_between = np.sum((group_mean - grand_mean) ** 2)
    ss_within = np.sum((table["y"] - group_mean) ** 2)
    ss_total = np.sum((table["y"] - grand_mean) ** 2)
    ms_within = ss_within / (n - k)
    f = (ss_between / (k - 1)) / ms_within
    return {"ss_between": ss_between, "ss_within": ss_within, "ss_total": ss_total,
            "df_between": k - 1, "df_within": n - k, "F": f, "p": stats.f.sf(f, k - 1, n - k),
            "eta_squared": ss_between / ss_total,
            "omega_squared": (ss_between - (k - 1) * ms_within) / (ss_total + ms_within)}

# %%
anova = one_way_anova(response, dose)
print(f"SS between {anova['ss_between']:.2f} + SS within {anova['ss_within']:.2f} = {anova['ss_between'] + anova['ss_within']:.2f};"
      f"  SS total {anova['ss_total']:.2f}")
print(f"F = {anova['F']:.2f} on {anova['df_between']} and {anova['df_within']} df, p = {anova['p']:.4f};"
      f"  eta^2 = {anova['eta_squared']:.2f}, omega^2 = {anova['omega_squared']:.2f}")
intercept_only = models.LinearModel(np.ones((len(response), 1)), response, ["intercept"])
f_nested, p_nested = models.nested_f_test(intercept_only, model)
print(f"the same F as a nested model test (Module 11): {f_nested:.2f}")
print(anova_lm(smf.ols("y ~ C(dose)", pd.DataFrame({"y": response, "dose": dose})).fit()))

fig, ax = plt.subplots()
for j, level in enumerate(doses):
    values = response[dose == level]
    ax.scatter(np.full(8, j) + rng.uniform(-0.1, 0.1, 8), values, s=20, color=plots.PALETTE["blue"])
    ax.plot([j - 0.3, j + 0.3], [values.mean()] * 2, color=plots.PALETTE["red"], linewidth=2)
ax.axhline(response.mean(), color="black", linestyle="--", label="grand mean")
ax.set_xticks(range(4), doses)
ax.set_ylabel("response")
ax.set_title("Between: red bars around the dashed line. Within: dots around the red bars")
ax.legend()
course.show(fig, "anova")

# %% [markdown]
# **What you see.** Between plus within equals total exactly. $F$ is well
# above 1 with a small [p-value](../../../docs/terms/p-value.md): the four means are not all equal. The same
# $F$ comes out of Module 11's nested model test (the intercept-only model
# against the model with dose), and `statsmodels` agrees. About a third of
# the variation is due to dose ($\omega^2 = 0.30$, a little below
# $\eta^2 = 0.37$).

# %% [markdown]
# ### Example 1: F equals t squared
#
# **Goal.** With only the control and high groups, check that the
# ANOVA $F$ from `one_way_anova` equals the square of the pooled t statistic.

# %%
keep = (dose == "control") | (dose == "high")
t = stats.ttest_ind(response[dose == "high"], response[dose == "control"]).statistic
print(f"t^2 = {t ** 2:.4f};  F = {one_way_anova(response[keep], dose[keep])['F']:.4f}")

# %% [markdown]
# **What you see.** $t^2$ and $F$ equal to every printed decimal.
#
# **Why.** With two groups the ANOVA and the pooled [t-test](../../../docs/terms/t-test.md) are the
# same linear model (eq. (7.5)), so $F = t^2$ exactly (Appendix B, eq. (B.6)).

# %% [markdown]
# ## 3. One precise question: contrasts
#
# A significant $F$ says *some* means differ, not which or how (Schad et al.
# 2020). A **contrast** asks one question as a weighted sum of the group
# means, with weights that add up to 0 (eq. (12.3)):
#
# $$L = \sum_{j=1}^{k} c_j \mu_j, \quad \sum_j c_j = 0; \qquad \hat{L} = \sum_j c_j \bar{y}_j, \quad \widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}$$
#
# where $c_j$ is the weight of group $j$ and $\hat\sigma^2 =
# \mathrm{MS}_{\text{within}}$. "High against control" is $(-1, 0, 0, 1)$;
# "any dose against control" is $(-1, \tfrac13, \tfrac13, \tfrac13)$; a
# steady trend over four equally spaced doses is $(-3, -1, 1, 3)$. Then
# $t = \hat L / \mathrm{SE}(\hat L)$ on $N - k$ degrees of freedom.
#
# With the **cell-means** coding the coefficients *are* the group means, so
# a contrast is simply weights times coefficients, and its variance comes
# from the model's $(\mathbf X^\top\mathbf X)^{-1}$ (Module 11). The library
# function works for any linear model, not only this one.

# %%
# Saved in the course library as biostat/models.py
def model_contrast(model, weights, level=0.95):
    """A contrast of the coefficients of a LinearModel (eq. (12.3)):
    L = sum of weights x coefficients, with SE = sigma sqrt(c'(X'X)^-1 c),
    its t test and confidence Interval. Returns a dict."""
    c = np.asarray(weights, dtype=float)
    estimate = c @ model.coef
    se = model.sigma * np.sqrt(c @ model.xtx_inverse @ c)
    t = estimate / se
    cutoff = stats.t.ppf(1 - (1 - level) / 2, model.df_residual)
    return {"estimate": estimate, "SE": se, "t": t, "p": 2 * stats.t.sf(abs(t), model.df_residual),
            "interval": estimation.Interval(estimate, estimate - cutoff * se, estimate + cutoff * se, level)}

# %%
X_means, mean_names = group_design(dose, doses, coding="means")
means_model = models.LinearModel(X_means, response, mean_names)
questions = {"high vs control": [-1, 0, 0, 1],
             "any dose vs control": [-1, 1 / 3, 1 / 3, 1 / 3],
             "linear trend": [-3, -1, 1, 3]}
rows = []
for question, weights in questions.items():
    result = model_contrast(means_model, weights)
    rows.append({"question": question, "weights": np.round(weights, 2), "estimate": result["estimate"],
                 "SE": result["SE"], "t": result["t"], "p": result["p"]})
course.show_table(pd.DataFrame(rows), digits=3)

fig, (top, bottom) = plt.subplots(2, 1, figsize=(6.5, 5), sharex=True, gridspec_kw={"height_ratios": [2, 1.4]})
top.errorbar(range(4), means_model.coef, yerr=means_model.se, fmt="o", color=plots.PALETTE["blue"], capsize=4)
top.set_ylabel("group mean +/- SE")
top.set_title("Each contrast is a set of weights on the group means")
for k, (question, weights) in enumerate(questions.items()):
    scaled = np.array(weights) / np.max(np.abs(weights))
    bottom.bar(np.arange(4) + (k - 1) * 0.25, scaled, 0.25, color=plots.PALETTE[["red", "orange", "purple"][k]],
               label=question)
bottom.axhline(0, color="black", linewidth=0.6)
bottom.set_ylabel("weight (scaled)")
bottom.set_xticks(range(4), doses)
bottom.legend(fontsize=7, ncol=3)
course.show(fig, "contrasts")

# %% [markdown]
# **What you see.** Each row answers one question with its own estimate,
# [standard error](../../../docs/terms/standard-error.md) and p-value. The weights below show exactly what is being
# compared: one group against another, one against the average of three, or
# a steady rise. With ordered doses the trend contrast uses every group and
# is usually the most powerful single question.
#
# **Coding schemes change the coefficients, not the fit.** The three codings
# of `group_design` describe the same four group means in different words:

# %%
fits = {}
for coding in ["treatment", "sum", "means"]:
    X_coded, coded_names = group_design(dose, doses, coding=coding)
    fits[coding] = models.LinearModel(X_coded, response, coded_names)
    print(f"{coding:>9} coding: " + ", ".join(f"{n} = {c:.2f}" for n, c in zip(coded_names, fits[coding].coef)))
print("identical fitted values:", np.allclose(fits["treatment"].fitted, fits["sum"].fitted)
      and np.allclose(fits["sum"].fitted, fits["means"].fitted))

# %% [markdown]
# **What you see.** Treatment coding reports differences from control, sum
# coding reports deviations from the average of the four group means, and
# cell-means coding reports the means themselves; all three predict exactly
# the same thing for every mouse. Always say which coding produced a
# reported coefficient.

# %% [markdown]
# ### Example 2: A contrast of your own
#
# **Goal.** Test "mid and high together against control and low
# together" with weights $(-\tfrac12, -\tfrac12, \tfrac12, \tfrac12)$ on the
# cell-means model.

# %%
result = model_contrast(means_model, [-0.5, -0.5, 0.5, 0.5])
print(f"L = {result['estimate']:.3f}, SE = {result['SE']:.3f}, p = {result['p']:.4f}, {result['interval']}")

# %% [markdown]
# **What you see.** A positive estimate between 1 and 2 with a
# small p-value.
#
# **Why.** The weights add up to 0, so the contrast compares groups
# rather than measuring a level, and they define exactly one question. Its
# SE is $\hat\sigma\sqrt{\sum c_j^2/n_j} = \hat\sigma\sqrt{4 \times 0.25/8}$.

# %% [markdown]
# ### Example 3: Which coding answers which question?
#
# **Goal.** From the sum-coded fit (`fits["sum"]`), recover the high
# dose's deviation from the grand mean. Sum coding leaves out the last level,
# whose deviation is minus the sum of the others.

# %%
high_effect = -np.sum(fits["sum"].coef[1:])
print(f"from the sum coding: {high_effect:.3f}; from the means: {means_model.coef[3] - np.mean(means_model.coef):.3f}")

# %% [markdown]
# **What you see.** The same number as the high group's mean minus
# the average of the four group means.
#
# **Why.** Sum coding forces the four deviations to add up to 0, so
# the one it does not report is fixed by the other three. Under sum coding a
# "main effect" is a deviation from the average of the groups, not a
# difference from control.

# %% [markdown]
# ## 4. Two factors: factorial designs and interaction
#
# A knockout study crosses two factors: genotype (wild type, knockout) and
# treatment (placebo, drug), 8 mice in each of the four combinations. The
# model gives each factor an effect and adds an **interaction** term for
# combinations that do not simply add up (eqs. (12.4)-(12.5)):
#
# $$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}, \qquad (\alpha\beta)_{ij} \ \text{captures} \ \big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big)$$
#
# where $y_{ijk}$ is mouse $k$ with genotype $i$ and treatment $j$, $\mu$ the
# overall level, $\alpha_i$ the genotype effect, $\beta_j$ the drug effect,
# and $\mu_{ij}$ the mean of each combination. The interaction is a
# **difference of differences**: the drug effect in one genotype minus the
# drug effect in the other. In the design matrix it is simply the product of
# the knockout column and the drug column.
#
# Crossing the factors is also efficient (Collins et al. 2009): every mouse
# informs both main effects, so each is estimated from all $N$ animals (eq.
# (12.5a)), where testing one factor at a time would need twice as many for
# the same precision:
#
# $$\operatorname{Var}\big(\hat\alpha_{\text{factorial}}\big) = \sigma^2\Big(\frac{1}{N/2} + \frac{1}{N/2}\Big) = \frac{4\sigma^2}{N}$$

# %%
genotype = np.repeat(["WT", "KO"], 16)
treatment = np.tile(np.repeat(["placebo", "drug"], 8), 2)
knockout = (genotype == "KO").astype(float)
drug = (treatment == "drug").astype(float)
outcome = 10 + 2 * drug * (1 - knockout) + rng.normal(0, 1, 32)    # the drug works only in wild type

X_factorial = np.column_stack([np.ones(32), knockout, drug, knockout * drug])
factorial = models.LinearModel(X_factorial, outcome, ["intercept", "KO", "drug", "KO x drug"])
course.show_table(factorial.table(), digits=3)

cell_means = pd.DataFrame({"genotype": genotype, "treatment": treatment, "y": outcome}) \
    .groupby(["genotype", "treatment"])["y"].mean().unstack()[["placebo", "drug"]]
difference_of_differences = (cell_means.loc["KO", "drug"] - cell_means.loc["KO", "placebo"]) \
    - (cell_means.loc["WT", "drug"] - cell_means.loc["WT", "placebo"])
print(f"difference of differences from the cell means: {difference_of_differences:.3f}")

fig, ax = plt.subplots(figsize=(6, 3.6))
for level, colour in [("WT", "blue"), ("KO", "red")]:
    ax.plot([0, 1], cell_means.loc[level], "o-", color=plots.PALETTE[colour], linewidth=2, label=level)
ax.set_xticks([0, 1], ["placebo", "drug"])
ax.set_ylabel("mean response")
ax.set_title("Lines that are not parallel: an interaction")
ax.legend()
course.show(fig, "interaction")

# %% [markdown]
# **What you see.** The interaction coefficient equals the difference of
# differences computed from the four cell means: the drug effect in
# knockouts minus the drug effect in wild type. We built in $-2$; this
# sample gives about $-3$, within two standard errors of it. In the
# **interaction plot** the wild-type line rises and the knockout line stays
# nearly flat. When there is an interaction, an overall "drug effect" averages two
# different stories and describes neither genotype; report the drug effect
# within each genotype instead.
#
# **The order of terms matters when the design is unbalanced.** A
# sequential sum of squares asks how much a term adds *after* the ones
# before it (eq. (12.5b)):
#
# $$\mathrm{SS}(B \mid A) = \mathrm{RSS}(y \sim A) - \mathrm{RSS}(y \sim A + B)$$
#
# where $\mathrm{RSS}(y \sim A)$ is the [residual](../../../docs/terms/residual.md) sum of squares of the model
# with factor A alone. In a balanced design, such as the one above, it does
# not matter whether genotype or drug comes first. When the factors are
# correlated (here most knockouts happened to get the drug), it does:

# %%
def residual_ss(columns):
    """RSS of a LinearModel with an intercept and the given columns."""
    X_fit = np.column_stack([np.ones(len(columns[0]))] + list(columns))
    return models.LinearModel(X_fit, y_unbalanced, ["c"] * X_fit.shape[1]).rss

knockout_u = np.r_[np.zeros(20), np.ones(20)]
drug_u = np.r_[(rng.random(20) < 0.2), (rng.random(20) < 0.8)].astype(float)    # knockouts mostly treated
y_unbalanced = 10 + 1.5 * knockout_u + 1.0 * drug_u + rng.normal(0, 1, 40)
rss_none = np.sum((y_unbalanced - y_unbalanced.mean()) ** 2)
rss_g, rss_d, rss_both = residual_ss([knockout_u]), residual_ss([drug_u]), residual_ss([knockout_u, drug_u])
print(f"drug entered first:       SS(drug) = {rss_none - rss_d:.2f}")
print(f"drug after genotype:      SS(drug | genotype) = {rss_g - rss_both:.2f}")

# %% [markdown]
# **What you see.** Entered first, drug gets credit for part of the genotype
# effect, because the two are tangled; after genotype it keeps only its own
# part. Report the order used, or use tests that adjust every term for all
# the others ("type II" or "type III" sums of squares).

# %% [markdown]
# ### Example 4: A genetic interaction is an interaction on a chosen scale
#
# **Goal.** [Genetic interaction screens](../../../docs/terms/genetic-interaction-score.md) (for example the DNA-damage maps of
# Guenole et al. 2013) measure the growth $W$ of single and double mutants
# relative to wild type. Mutant $a$ grows at $W_a = 0.8$, mutant $b$ at
# $W_b = 0.7$, the double mutant at $W_{ab} = 0.35$. Is that more than the two
# defects combined?
#
# The answer depends on what "combined" means. Screens use the
# **multiplicative** [expectation](../../../docs/terms/expected-value.md), so the interaction score is
#
# $$\varepsilon_{ab} = W_{ab} - W_a W_b$$
#
# where $\varepsilon_{ab} < 0$ (a sicker double mutant than expected) is a
# negative or aggravating interaction. On the log scale the multiplicative
# model is additive, $\log W_{ab} = \log W_a + \log W_b$ under no
# interaction, so $\log W_{ab} - \log W_a - \log W_b$ is the interaction
# coefficient of a linear model of $\log W$ (eq. (12.4)). A differential
# screen repeats the measurement with a drug and compares the two scores
# with $z = (\varepsilon_{\text{drug}} - \varepsilon_{\text{untreated}}) / \sqrt{\text{SE}_{\text{drug}}^2 + \text{SE}_{\text{untreated}}^2}$
# (eq. (12.8)).

# %%
W_a, W_b, W_ab = 0.8, 0.7, 0.35
print(f"multiplicative expectation {W_a * W_b:.2f}, epsilon = {W_ab - W_a * W_b:.2f}")
print(f"additive expectation {W_a + W_b - 1:.2f}, difference = {W_ab - (W_a + W_b - 1):.2f}")
print(f"log-scale interaction coefficient = {np.log(W_ab) - np.log(W_a) - np.log(W_b):.2f}")
eps_untreated, se_untreated, eps_drug, se_drug = -0.02, 0.03, -0.21, 0.04
z = (eps_drug - eps_untreated) / np.sqrt(se_drug ** 2 + se_untreated ** 2)
print(f"differential interaction {eps_drug - eps_untreated:.2f}, z = {z:.1f}, p = {2 * stats.norm.sf(abs(z)):.5f}")

# %% [markdown]
# **What you see.** The double mutant grows at 0.35 where 0.56 was
# expected, $\varepsilon = -0.21$: an aggravating interaction. Under an
# additive expectation ($W_a + W_b - 1 = 0.5$) the same data give $-0.15$,
# and on the log scale the coefficient is $-0.47$. The differential score,
# $-0.19$ with $z \approx -3.8$, says the interaction appears under the drug.
#
# **Why.** "Interaction" means "not what the reference model predicts", so its
# size, and even its sign, depend on the scale of the reference model. Say
# which scale the score is on before comparing scores across screens. The
# choice matters in real data: Mani et al. (2008) compared four definitions in
# yeast and found that they can lead to different conclusions.

# %% [markdown]
# ## 5. All pairs at once: Tukey's intervals and an estimation plot
#
# Sometimes every pair of groups is of interest: six pairs among four
# doses. Six separate 95% intervals would together miss more often than 5%
# of the time (Module 08). Tukey's method widens each interval just enough
# that all of them hold together with 95% confidence (eq. (12.7)):
#
# $$\bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\, \hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}$$
#
# where $q_{1-\alpha;\,k,\,N-k}$ is the [quantile](../../../docs/terms/quantile.md) of the **studentized range**,
# the distribution of the largest minus the smallest of $k$ group means in
# units of their standard error; `stats.studentized_range` gives it.

# %%
# Saved in the course library as biostat/models.py
def tukey_intervals(values, groups, level=0.95):
    """Tukey's simultaneous intervals for every pairwise difference of group
    means (eq. (12.7)). Returns a list of (label, Interval)."""
    table = pd.DataFrame({"y": np.asarray(values, dtype=float), "group": np.asarray(groups)})
    summary = table.groupby("group", sort=False)["y"].agg(["mean", "count"])
    k, n = len(summary), len(table)
    sigma = np.sqrt(np.sum((table["y"] - table.groupby("group")["y"].transform("mean")) ** 2) / (n - k))
    q = stats.studentized_range.ppf(level, k, n - k)
    labels = list(summary.index)
    result = []
    for i in range(k):
        for j in range(i + 1, k):
            difference = summary["mean"].iloc[j] - summary["mean"].iloc[i]
            half = q / np.sqrt(2) * sigma * np.sqrt(1 / summary["count"].iloc[i] + 1 / summary["count"].iloc[j])
            result.append((f"{labels[j]} - {labels[i]}",
                           estimation.Interval(difference, difference - half, difference + half, level)))
    return result

# %%
pairs = tukey_intervals(response, dose)
reference = pairwise_tukeyhsd(response, dose)
print("statsmodels half-widths:", np.round(np.unique(np.round((reference.confint[:, 1] - reference.confint[:, 0]) / 2, 4)), 3))
print("our half-widths:        ", np.round(np.unique(np.round([iv.width() / 2 for _, iv in pairs], 4)), 3))

fig, ax = plt.subplots(figsize=(6.5, 3.6))
plots.interval_plot(ax, [iv for _, iv in pairs], labels=[label for label, _ in pairs], reference=0,
                    title="All six differences, holding together with 95% confidence")
ax.set_xlabel("difference in means")
course.show(fig, "tukey")

# %% [markdown]
# **What you see.** Our intervals have the same half-width as `statsmodels`
# (all groups have 8 mice, so all six intervals are equally wide). Intervals
# that cross 0 are pairs the data cannot tell apart. Each is wider than a
# single t interval would be: the price of looking at all pairs at once.
#
# A table of p-values hides the sizes of the differences. An **estimation
# plot** (Ho et al. 2019) shows the data and the differences together: every
# mouse on top, and below, each group's difference from control with its 95%
# interval and the [bootstrap](../../../docs/terms/bootstrap.md) distribution it comes from (Module 05), drawn as
# a half violin with the library's kernel density (Module 03).

# %%
GROUP_COLOURS = plots.GROUP_COLOURS    # the library's group colours, so the function below can use them by name

# %%
# Saved in the course library as biostat/plots.py
def estimation_plot(fig, groups, reference, rng, n_resamples=4000, colors=None, ylabel="value", title=""):
    """A Cumming estimation plot. Top: every value, jittered, with each
    group's mean +/- SD. Bottom: each group's difference in means from the
    reference group, with its bootstrap distribution (a half violin) and
    95% percentile interval.

    fig        a matplotlib figure (or subfigure)
    groups     a dict {name: values}, in the order to draw
    reference  the name of the group the others are compared with
    """
    names = list(groups)
    colours = colors or GROUP_COLOURS
    top, bottom = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 2]})
    base = np.asarray(groups[reference], dtype=float)
    for k, name in enumerate(names):
        values = np.asarray(groups[name], dtype=float)
        colour = colours[k % len(colours)]
        top.scatter(k + rng.uniform(-0.12, 0.12, len(values)), values, s=14, color=colour, alpha=0.8)
        top.errorbar(k + 0.28, np.mean(values), yerr=np.std(values, ddof=1), fmt="o", color="black", capsize=3)
        if name == reference:
            continue
        boot = np.array([np.mean(rng.choice(values, len(values))) - np.mean(rng.choice(base, len(base)))
                         for _ in range(n_resamples)])
        grid = np.linspace(boot.min(), boot.max(), 200)
        density = describe.kernel_density(boot, grid)
        bottom.fill_betweenx(grid, k, k + 0.35 * density / density.max(), color=colour, alpha=0.5)
        low, high = np.percentile(boot, [2.5, 97.5])
        bottom.plot([k, k], [low, high], color="black", linewidth=2)
        bottom.plot(k, np.mean(values) - np.mean(base), "o", color="black")
    bottom.axhline(0, color="#636363", linestyle="--", linewidth=1)
    top.set_ylabel(ylabel)
    top.set_title(title)
    bottom.set_ylabel(f"difference from {reference}")
    bottom.set_xticks(range(len(names)), names)
    return top, bottom

# %% [markdown]
# `fill_betweenx` shades between two curves drawn sideways: from the
# vertical line at the group's position to the scaled density. The
# library's `GROUP_COLOURS` (Module 03) colour the groups, and
# `describe.kernel_density` is the KDE of Module 03.

# %%
fig = plt.figure(figsize=(6.5, 6))
estimation_plot(fig, {level: response[dose == level] for level in doses}, "control", rng,
                      ylabel="response", title="Every mouse, and every dose's difference from control")
course.show(fig, "estimation_plot")

# %% [markdown]
# **What you see.** The top panel shows that the groups overlap a lot even
# where the means differ. The bottom panel answers the scientific question
# directly: the low dose's difference from control is small and its interval
# covers 0, while the mid and high doses are clearly higher, by about 1.5
# units, with almost the whole bootstrap distribution above 0.

# %% [markdown]
# ## 6. "Significant in men, not in women" is not a difference
#
# A common sentence in papers: "the drug lowered the marker in men
# ($p = 0.01$) but not in women ($p = 0.2$), so the effect is sex-specific".
# That conclusion does not follow: the difference between "significant" and
# "not significant" is not itself significant (Gelman and Stern 2006). The
# error is common: of 157 neuroscience articles that made such a comparison,
# 79 did it the wrong way (Nieuwenhuis et al. 2011). To ask whether the
# effects differ, test the difference directly (eq. (12.8)):
#
# $$z = \frac{\hat\beta_{\text{men}} - \hat\beta_{\text{women}}}{\sqrt{\text{SE}_{\text{men}}^2 + \text{SE}_{\text{women}}^2}}$$
#
# where $\hat\beta$ is the drug effect estimated within each sex and SE its
# standard error (from independent groups). In one model this is the
# drug-by-sex **interaction** of Section 4.
#
# How often does the misleading sentence appear when the drug works equally
# well in both sexes? We simulate 2,000 studies, 30 people per arm and sex,
# with the same true effect (half an SD) for everyone.

# %%
def effect_by_sex(n_per_arm, effect, rng):
    """Drug effect and SE within each sex, and the interaction test (eq. (12.8))."""
    results = {}
    for sex in ("men", "women"):
        control = rng.normal(0, 1, n_per_arm)
        treated = rng.normal(-effect, 1, n_per_arm)
        estimate = treated.mean() - control.mean()
        se = np.sqrt(treated.var(ddof=1) / n_per_arm + control.var(ddof=1) / n_per_arm)
        results[sex] = (estimate, se, 2 * stats.t.sf(abs(estimate / se), 2 * n_per_arm - 2))
    z = (results["men"][0] - results["women"][0]) / np.sqrt(results["men"][1] ** 2 + results["women"][1] ** 2)
    return results["men"][2], results["women"][2], 2 * stats.norm.sf(abs(z))


studies = np.array([effect_by_sex(30, 0.5, rng) for _ in range(2000)])
one_only = np.mean((studies[:, 0] < 0.05) != (studies[:, 1] < 0.05))
print(f"same true effect in both sexes: significant in exactly one sex in {one_only:.0%} of studies; "
      f"the direct test of the difference is significant in {np.mean(studies[:, 2] < 0.05):.1%}")

# %% [markdown]
# **What you see.** With the same effect in both sexes, about half of all
# studies find it "significant" in one sex and not the other, purely because
# each subgroup has modest [power](../../../docs/terms/power.md). The direct test of the difference rejects
# at about the promised 5%. Always test the interaction (or the difference
# in effects) before claiming that an effect differs between groups.
#

# %% [markdown]
# ## What to take away
#
# 1. ANOVA is a linear model with one 0/1 column per group; total SS =
#    between + within, and $F$ compares their mean squares.
# 2. A significant $F$ says little; contrasts ask the real questions, each
#    with an estimate and an interval.
# 3. Codings change the coefficients' meaning, not the fit: say which you used.
# 4. An interaction is a difference of differences; with one, report effects
#    within each level. In unbalanced designs the order of terms matters.
# 5. For all pairs use Tukey's intervals, and show comparisons with an
#    estimation plot rather than a table of p-values.
# 6. "Significant in one group, not in the other" is not evidence of a
#    difference; test the difference (the interaction) directly.
#
# ## Sources
#
# - Collins LM, Dziak JJ, Li R (2009). Design of experiments with multiple independent variables: a resource management perspective on complete and reduced factorial designs. *Psychological Methods* 14(3):202-224. [doi](https://doi.org/10.1037/a0015826)
# - Gelman A, Stern H (2006). The difference between "significant" and "not significant" is not itself statistically significant. *The American Statistician* 60(4):328-331. [doi](https://doi.org/10.1198/000313006X152649)
# - Guenole A, et al. (2013). Dissection of DNA damage responses using multiconditional genetic interaction maps. *Molecular Cell* 49(2):346-358. [doi](https://doi.org/10.1016/j.molcel.2012.11.023)
# - Ho J, Tumkaya T, Aryal S, Choi H, Claridge-Chang A (2019). Moving beyond P values: data analysis with estimation graphics. *Nature Methods* 16(7):565-566. [doi](https://doi.org/10.1038/s41592-019-0470-3)
# - Lakens D (2013). Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. *Frontiers in Psychology* 4:863. [doi](https://doi.org/10.3389/fpsyg.2013.00863)
# - Mani R, St Onge RP, Hartman JL, Giaever G, Roth FP (2008). Defining genetic interaction. *PNAS* 105(9):3461-3466. [doi](https://doi.org/10.1073/pnas.0712255105)
# - Nieuwenhuis S, Forstmann BU, Wagenmakers EJ (2011). Erroneous analyses of interactions in neuroscience: a problem of significance. *Nature Neuroscience* 14(9):1105-1107. [doi](https://doi.org/10.1038/nn.2886)
# - Schad DJ, Vasishth S, Hohenstein S, Kliegl R (2020). How to capitalize on a priori contrasts in linear (mixed) models: a tutorial. *Journal of Memory and Language* 110:104038. [doi](https://doi.org/10.1016/j.jml.2019.104038)
#
# **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.ipynb).
