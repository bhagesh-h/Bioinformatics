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
# # Module 11: Linear regression as the core framework
#
# **Curriculum link:** `stats.md` -> Topic 11, equations (11.1)-(11.13)
# ([Topic 11](../../../stats.md#topic-11-linear-regression-as-the-core-framework))
# **Assumes:** `F6`, `07`, `10`.
#
# **Next:** [Module 12 ANOVA and contrasts](12_anova_and_contrasts.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [least squares](../../../glossary.md#least-squares) with matrices, the hat matrix and SEs, eqs. (11.1)-(11.5) | matrix algebra (`X.T @ X`, `np.linalg.solve`) |
# | nested F tests and $R^2$, eqs. (11.6)-(11.7) | `anova_lm` |
# | confidence vs [prediction intervals](../../../glossary.md#prediction-interval), eqs. (11.8)-(11.9) | `get_prediction` |
# | [leverage](../../../glossary.md#leverage-and-cooks-distance), Cook's distance, [VIF](../../../glossary.md#variance-inflation-factor), eqs. (11.10)-(11.12) | |
# | [splines](../../../glossary.md#spline), eq. (11.13) | `bs()` in a formula |
#
# **Where this fits.** [Correlation](../../../glossary.md#correlation) (Module 10) measures association; a linear
# model describes it with an equation, adjusts for other variables, and
# underlies almost every later method: [ANOVA](../../../glossary.md#anova) (12), [GLMs](../../../glossary.md#generalised-linear-model) (13), [mixed models](../../../glossary.md#mixed-model)
# (14) and the omics pipelines.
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

OUT = setup("11_linear_models")
rng = np.random.default_rng(11)

# %% [markdown]
# ## 1. Least squares with matrices
#
# (eqs. (11.1)-(11.5)):
#
# $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \quad \hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}, \quad \mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top, \quad \operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1}, \quad \hat\sigma^2 = \frac{\mathrm{RSS}}{n-p}$$
#
# where $\mathbf y$ is the outcome vector, $\mathbf X$ the $n \times p$ design
# matrix (a column of 1s and one column per predictor), $\boldsymbol\beta$ the
# coefficients, $\mathbf H$ the hat matrix ($\hat{\mathbf y} = \mathbf{H}\mathbf{y}$),
# RSS the [residual](../../../glossary.md#residual) sum of squares and $t_j = \hat\beta_j / \mathrm{SE}(\hat\beta_j)$
# the t statistic.
#
# **What this cell does.** Simulates expression depending on age and sex, builds
# $\mathbf X$, computes $\hat{\boldsymbol\beta}$, SEs and t by the formulas, and
# compares with the library. **Output:** a table.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `X.T @ X` | `t(X) %*% X` or `crossprod(X)` | matrix product $\mathbf X^\top \mathbf X$ |
# | `np.linalg.solve(A, b)` | `solve(A, b)` | solve $\mathbf A \mathbf x = \mathbf b$ (never invert when you can solve) |
# | `np.column_stack([...])` | `cbind(...)` | put columns side by side |

# %%
n = 60
d = pd.DataFrame({"age": rng.uniform(20, 70, n), "sex": rng.integers(0, 2, n)})
d["expr"] = 5 + 0.04 * d["age"] + 0.8 * d["sex"] + rng.normal(0, 0.7, n)
X = np.column_stack([np.ones(n), d["age"], d["sex"]]); y = d["expr"].values
beta = np.linalg.solve(X.T @ X, X.T @ y)
resid = y - X @ beta; p = X.shape[1]; sigma2 = resid @ resid / (n - p)
se = np.sqrt(np.diag(sigma2 * np.linalg.inv(X.T @ X)))
fit = smf.ols("expr ~ age + sex", d).fit()
show_table(pd.DataFrame({"by hand: beta": beta, "SE": se, "t": beta / se, "library beta": fit.params.values,
                         "library SE": fit.bse.values}, index=["intercept", "age", "sex"]), digits=4)

# %% [markdown]
# **What you see.** The formulas reproduce the library exactly. The sex
# coefficient is the difference between sexes *at the same age*.
#
# %% [markdown]
# **What this cell does.** Plots expression against age coloured by sex, with
# the fitted model drawn as two parallel lines (one per sex) from the
# coefficients computed by hand. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.8)); ages = np.array([20, 70])
for sx, col in [(0, "blue"), (1, "red")]:
    m_ = d["sex"] == sx
    ax.scatter(d.age[m_], d.expr[m_], color=COLORS[col], s=15, label=f"sex = {sx}")
    ax.plot(ages, beta[0] + beta[1] * ages + beta[2] * sx, color=COLORS[col])
ax.set_xlabel("age"); ax.set_ylabel("expression"); ax.legend(fontsize=8)
ax.set_title(f"slope per year {beta[1]:.3f}; gap between sexes {beta[2]:.2f}")
show(fig, "two_lines")

# %% [markdown]
# **What you see.** Each coefficient is a piece of the picture: the intercept
# places the blue line, the age coefficient is the common slope, and the sex
# coefficient is the vertical gap between the lines.
#
# ## 2. Nested F test and $R^2$
#
# (eqs. (11.6)-(11.7)):
#
# $$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)}, \qquad R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \quad R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}$$
#
# where model 0 is nested in model 1, $p$ counts coefficients and TSS is the
# total sum of squares around $\bar y$.
#
# **What this cell does.** Adds 1 to 20 pure-noise predictors and tracks $R^2$ and
# adjusted $R^2$; then F-tests whether 10 noise predictors add anything.
# **Output:** a figure and an F test.

# %%
r2, r2a = [], []
dn = d.copy()
for k in range(21):
    if k > 0:
        dn[f"noise{k}"] = rng.normal(0, 1, n)
    f_ = smf.ols("expr ~ " + " + ".join(["age", "sex"] + [f"noise{j}" for j in range(1, k + 1)]), dn).fit()
    r2.append(f_.rsquared); r2a.append(f_.rsquared_adj)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(r2, "o-", color=COLORS["red"], label="R^2"); ax.plot(r2a, "o-", color=COLORS["blue"], label="adjusted R^2")
ax.set_xlabel("pure-noise predictors added"); ax.set_ylabel("value"); ax.legend(); ax.set_title("R^2 always rises; it cannot select models")
show(fig, "r2_noise")
small = smf.ols("expr ~ age + sex", dn).fit(); big = smf.ols("expr ~ age + sex + " + " + ".join(f"noise{j}" for j in range(1, 11)), dn).fit()
print(anova_lm(small, big))

# %% [markdown]
# **What you see.** $R^2$ climbs with every useless predictor; adjusted $R^2$
# does not. The F test correctly finds no evidence for the 10 noise predictors.
# Neither is a validation metric (Topic 31).
#
# ## 3. Confidence versus prediction intervals
#
# (eqs. (11.8)-(11.9)):
#
# $$\hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0} \ \text{(mean)}, \qquad \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0} \ \text{(new observation)}$$
#
# where $\mathbf x_0$ is a new [covariate](../../../glossary.md#covariate) vector and $\hat y_0$ its prediction.
#
# **What this cell does.** Fits expression on age and draws both bands.

# %%
f1 = smf.ols("expr ~ age", d).fit()
grid = pd.DataFrame({"age": np.linspace(15, 75, 100)})
pr = f1.get_prediction(grid).summary_frame(alpha=0.05)
fig, ax = plt.subplots()
ax.fill_between(grid.age, pr.obs_ci_lower, pr.obs_ci_upper, color=COLORS["orange"], alpha=0.2, label="95% prediction interval")
ax.fill_between(grid.age, pr.mean_ci_lower, pr.mean_ci_upper, color=COLORS["blue"], alpha=0.35, label="95% CI for the mean")
ax.plot(grid.age, pr["mean"], color=COLORS["blue"]); ax.scatter(d.age, d.expr, s=12, color="black")
ax.set_xlabel("age"); ax.set_ylabel("expression"); ax.legend(loc="upper left")
ax.set_title("The PI never shrinks to zero; the CI does as n grows")
show(fig, "ci_vs_pi")

# %% [markdown]
# **What you see.** The CI (where the mean line is) is narrow; the PI (where a
# new person will land) is wide, because of the "+1": individual noise that no
# amount of data removes.
#
# ## 4. Leverage, influence and collinearity
#
# (eqs. (11.10)-(11.12)):
#
# $$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i, \qquad D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}, \qquad \mathrm{VIF}_j = \frac{1}{1 - R_j^2}$$
#
# where $h_{ii}$ is the leverage of point $i$ (how unusual its predictors are),
# $r_i$ its standardised residual, $D_i$ Cook's distance (its influence), and
# $R_j^2$ the $R^2$ of predictor $j$ regressed on the others.
#
# **What this cell does.** Adds one point far out in age with a low value,
# computes leverage and Cook's D, and compares slopes with and without it; then
# computes the VIF for two nearly collinear predictors. **Output:** a figure and
# numbers.

# %%
d2 = pd.concat([d, pd.DataFrame({"age": [120], "sex": [0], "expr": [5.0]})], ignore_index=True)
f2 = smf.ols("expr ~ age", d2).fit(); infl = f2.get_influence()
h = infl.hat_matrix_diag; D = infl.cooks_distance[0]
print(f"new point: leverage {h[-1]:.2f} (flag > 2p/n = {2 * 2 / len(d2):.2f}), Cook's D {D[-1]:.2f} (flag > 4/n = {4 / len(d2):.2f})")
print(f"slope without the point {f1.params['age']:.4f}, with it {f2.params['age']:.4f}")
fig, ax = plt.subplots()
sc = ax.scatter(d2.age, d2.expr, c=D, cmap="viridis", s=20 + 200 * D / D.max())
g = np.array([15, 125]); ax.plot(g, f1.params["Intercept"] + f1.params["age"] * g, ls="--", color=COLORS["grey"], label="without")
ax.plot(g, f2.params["Intercept"] + f2.params["age"] * g, color=COLORS["red"], label="with the point")
plt.colorbar(sc, ax=ax, label="Cook's distance"); ax.legend(); ax.set_xlabel("age"); ax.set_ylabel("expression")
ax.set_title("High leverage + large residual = influence")
show(fig, "influence")
x1 = rng.normal(0, 1, 100); x2 = x1 + rng.normal(0, 0.1, 100)
r2_12 = np.corrcoef(x1, x2)[0, 1] ** 2
print(f"VIF of x1 given x2: {1 / (1 - r2_12):.1f}  (SE inflated {np.sqrt(1 / (1 - r2_12)):.1f}x)")

# %% [markdown]
# **What you see.** One point with extreme age drags the slope; it has both high
# leverage and a large residual, hence a large Cook's D. Two nearly identical
# predictors have a VIF near 100: each coefficient's SE is 10 times larger than
# with either alone.
#
# ## 5. Nonlinearity with splines
#
# A [linear model](../../../glossary.md#linear-regression) is linear in the *coefficients*, so curves are fitted with basis
# functions (eq. (11.13)):
#
# $$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x)$$
#
# where $B_1, \dots, B_K$ are fixed curves (a spline basis) and $K$ sets how
# flexible the fit is.
#
# **What this cell does.** Fits a straight line and a natural spline with 5
# [degrees of freedom](../../../glossary.md#degrees-of-freedom) to a dose-response curve. **Output:** a figure.

# %%
dr = pd.DataFrame({"dose": rng.uniform(0, 10, 120)})
dr["resp"] = 10 / (1 + np.exp(-(dr.dose - 5))) + rng.normal(0, 0.8, 120)
lin = smf.ols("resp ~ dose", dr).fit(); spl = smf.ols("resp ~ cr(dose, df=5)", dr).fit()
gd = pd.DataFrame({"dose": np.linspace(0, 10, 200)})
fig, ax = plt.subplots()
ax.scatter(dr.dose, dr.resp, s=10, color=COLORS["grey"])
ax.plot(gd.dose, lin.predict(gd), color=COLORS["red"], label=f"straight line (R^2 {lin.rsquared:.2f})")
ax.plot(gd.dose, spl.predict(gd), color=COLORS["blue"], lw=2, label=f"natural spline, 5 df (R^2 {spl.rsquared:.2f})")
ax.set_xlabel("dose"); ax.set_ylabel("response"); ax.legend(); ax.set_title("Linear in the coefficients, curved in dose")
show(fig, "spline")

# %% [markdown]
# **What you see.** The straight line misses the S-shape; the spline follows it
# with 5 coefficients, and it is still an ordinary linear model.
#
# # Problems
#
# ## Problem 1: The hat matrix
#
# **Your task.** Compute $\mathbf H$ for the section 1 data and check that
# $\mathbf{H}\mathbf{y}$ equals the fitted values and that the leverages
# $h_{ii}$ sum to $p = 3$.
#
# **What you should see.** `True`, and a sum of leverages of 3.000.

# %%
with exercise():
    H = X @ np.linalg.inv(X.T @ X) @ ___
    print("Hy equals fitted values:", np.allclose(H @ y, fit.fittedvalues))
    print(f"sum of leverages: {np.trace(___):.3f}")
## SOLUTION (uncomment to check)
# H = X @ np.linalg.inv(X.T @ X) @ X.T
# print("Hy equals fitted values:", np.allclose(H @ y, fit.fittedvalues))
# print(f"sum of leverages: {np.trace(H):.3f}")

# %% [markdown]
# **Explanation.** $\mathbf H$ projects $\mathbf y$ onto the columns of
# $\mathbf X$ (Topic 16); its trace is the number of coefficients.
#
# ## Problem 2: Prediction interval coverage
#
# **Your task.** Simulate a new person at age 50 from the true model 1,000 times
# and count how often they fall inside the 95% PI of section 3's fit.
#
# **What you should see.** About 95% (the CI would cover far fewer).

# %%
with exercise():
    row = f1.get_prediction(pd.DataFrame({"age": [50]})).summary_frame(alpha=0.05)
    new = 5 + 0.04 * 50 + 0.8 * rng.integers(0, 2, 1000) + rng.normal(0, 0.7, 1000)
    print(f"inside PI: {np.mean((new > row.obs_ci_lower.iloc[0]) & (new < row.obs_ci_upper.iloc[0])):.3f};  "
          f"inside CI: {np.mean((new > row.mean_ci_lower.iloc[0]) & (new < ___)):.3f}")
## SOLUTION (uncomment to check)
# row = f1.get_prediction(pd.DataFrame({"age": [50]})).summary_frame(alpha=0.05)
# new = 5 + 0.04 * 50 + 0.8 * rng.integers(0, 2, 1000) + rng.normal(0, 0.7, 1000)
# print(f"inside PI: {np.mean((new > row.obs_ci_lower.iloc[0]) & (new < row.obs_ci_upper.iloc[0])):.3f};  "
#       f"inside CI: {np.mean((new > row.mean_ci_lower.iloc[0]) & (new < row.mean_ci_upper.iloc[0])):.3f}")

# %% [markdown]
# **Explanation.** The CI is about the mean line and covers individuals poorly;
# use the PI for statements about a new patient or sample. (The model here omits
# sex, so its residual SD absorbs the sex effect.)
#
# ## What to take away
#
# 1. $\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$;
#    SEs from $\hat\sigma^2(\mathbf X^\top \mathbf X)^{-1}$.
# 2. $R^2$ always rises; compare nested models with F.
# 3. CI for the mean line, PI for a new observation.
# 4. Check leverage, Cook's D and VIF.
# 5. Splines make curves with a linear model.
#
# **Next:** [Module 12](12_anova_and_contrasts.ipynb).
