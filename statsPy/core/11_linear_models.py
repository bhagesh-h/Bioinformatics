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

# %% [markdown]
# ## Where we are
#
# Module 10 measured how two variables move together. A [correlation](../../../glossary.md#correlation) is one
# number; a **[linear model](../../../glossary.md#linear-regression)** writes the relationship as an equation, can
# hold other variables fixed while it looks at one, and says how sure it is
# of every part. F6 fitted one straight line with one predictor. Real
# experiments have several: a gene's expression depends on age *and* sex
# *and* treatment *and* batch. This module fits them all at once with
# matrices, and builds the tools to check the fit.
#
# Almost everything later is a linear model in disguise: the [t-test](../../../glossary.md#t-test)
# (Module 07, eq. (7.5)), [ANOVA](../../../glossary.md#anova) (12), [GLMs](../../../glossary.md#generalised-linear-model) (13), [mixed models](../../../glossary.md#mixed-model) (14), batch
# correction (19) and the RNA-seq pipelines (20). So the fitting code becomes
# a class in the library, `models.LinearModel`, that later modules reuse.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the model $\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon$ and [least squares](../../../glossary.md#least-squares) with matrices, eqs. (11.1)-(11.3) | the matrix product `@`, `np.linalg.inv`; a class that does the fitting |
# | [standard errors](../../../glossary.md#standard-error) and t tests, what one coefficient means, eqs. (11.4)-(11.5a) | a coefficient plot |
# | nested F tests and $R^2$, eqs. (11.6)-(11.7) | |
# | confidence versus [prediction intervals](../../../glossary.md#prediction-interval), eqs. (11.8)-(11.9) | |
# | [leverage](../../../glossary.md#leverage-and-cooks-distance), Cook's distance and [VIF](../../../glossary.md#variance-inflation-factor), eqs. (11.10)-(11.12) | [residual](../../../glossary.md#residual) diagnostic plots |
# | curves with a linear model: [splines](../../../glossary.md#spline), eq. (11.13) | `scipy.interpolate.BSpline` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "stats.md").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                                     # numpy: arrays, matrices, random numbers
import pandas as pd                                    # pandas: tables
import matplotlib.pyplot as plt                        # matplotlib: figures
from scipy import stats                                # scipy.stats: distributions and tests
from scipy.interpolate import BSpline                  # scipy: spline basis functions (section 6)
import statsmodels.formula.api as smf                  # statsmodels: reference regression fits
import course                                          # course helpers: course.show(), course.check()
from course import ___, exercise                       # the blank and the problem wrapper
from biostat import plots, estimation                  # course library

course.setup("11_linear_models")
rng = np.random.default_rng(11)

# %% [markdown]
# ## 1. Many predictors at once: the model as matrices
#
# Sixty people: a gene's expression, their age and their sex. Expression
# rises with age, and is higher in one sex at any age. One equation holds it
# all (eq. (11.1)):
#
# $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \mathbb{E}[\boldsymbol\varepsilon] = \mathbf{0}, \quad \operatorname{Var}(\boldsymbol\varepsilon) = \sigma^2\mathbf{I}$$
#
# where $\mathbf y$ lists the $n$ outcomes, $\mathbf X$ is the **design
# matrix** with one row per person and one column per coefficient (a column
# of 1s for the intercept, then age, then sex coded 0/1), $\boldsymbol\beta$
# lists the $p$ coefficients, and $\boldsymbol\varepsilon$ the errors, with
# mean 0 and the same [variance](../../../glossary.md#variance) $\sigma^2$ for everyone, independent of each
# other ($\mathbf I$ is the identity matrix). Row $i$ reads
# $y_i = \beta_0 + \beta_1\,\text{age}_i + \beta_2\,\text{sex}_i + \varepsilon_i$.
#
# Least squares picks the $\boldsymbol\beta$ with the smallest sum of
# squared residuals (F6). With matrices the answer is one line (eqs.
# (11.2)-(11.3)):
#
# $$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}, \qquad \hat{\mathbf y} = \mathbf{H}\mathbf y, \quad \mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top$$
#
# where $\mathbf X^\top$ is the transpose (rows and columns swapped),
# $(\cdot)^{-1}$ the matrix inverse, and $\mathbf H$ the **hat matrix**: it
# turns the outcomes into the fitted values ("puts the hat on $y$").
# Geometrically, $\hat{\mathbf y}$ is the shadow of $\mathbf y$ on the space
# the columns of $\mathbf X$ span (Topic 16).
#
# In Python `@` multiplies matrices and `.T` transposes. We first build
# $\mathbf X$ and compute $\hat{\boldsymbol\beta}$ by hand.

# %%
n = 60
people = pd.DataFrame({"age": rng.uniform(20, 70, n), "sex": rng.integers(0, 2, n)})
people["expression"] = 5 + 0.04 * people["age"] + 0.8 * people["sex"] + rng.normal(0, 0.7, n)

X = np.column_stack([np.ones(n), people["age"], people["sex"]])
y = people["expression"].to_numpy()
beta = np.linalg.inv(X.T @ X) @ X.T @ y
print("X has shape", X.shape, "; first rows:\n", np.round(X[:3], 2))
print("beta-hat (intercept, age, sex):", np.round(beta, 4))

# %% [markdown]
# **What you see.** $\mathbf X$ has 60 rows and 3 columns. The estimates are
# close to the truth we built in (5, 0.04 and 0.8), but not equal to it:
# the noise moves them a little.
#
# Everything else a linear model reports follows from the same few
# matrices, so we collect it in a **class** (F3): the data go in once, and
# the results are attributes and methods. Section 2 explains the standard
# errors and t values it computes, section 4 the intervals, section 5 the
# leverage.

# %%
# Saved in the course library as biostat/models.py
class LinearModel:
    """A linear model y = X beta + error, fitted by least squares with
    matrices (eqs. (11.1)-(11.5)).

    X      the n x p design matrix: a column of 1s, then one column per predictor
    y      the n outcomes
    names  one name per column of X
    After fitting: coef, se, fitted, residuals, rss, df_residual, sigma,
    leverage (the diagonal of the hat matrix).
    """

    def __init__(self, X, y, names):
        self.X = np.asarray(X, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.names = list(names)
        self.n, self.p = self.X.shape
        self.xtx_inverse = np.linalg.inv(self.X.T @ self.X)
        self.coef = self.xtx_inverse @ self.X.T @ self.y                  # eq. (11.2)
        self.fitted = self.X @ self.coef
        self.residuals = self.y - self.fitted
        self.rss = np.sum(self.residuals ** 2)
        self.df_residual = self.n - self.p
        self.sigma = np.sqrt(self.rss / self.df_residual)                 # eq. (11.4)
        self.se = self.sigma * np.sqrt(np.diag(self.xtx_inverse))
        # leverage h_ii = x_i' (X'X)^-1 x_i for every row i at once (eq. (11.10))
        self.leverage = np.sum((self.X @ self.xtx_inverse) * self.X, axis=1)

    def table(self):
        """Estimates, standard errors, t values and p-values (eq. (11.5))."""
        t = self.coef / self.se
        p = 2 * stats.t.sf(np.abs(t), self.df_residual)
        return pd.DataFrame({"estimate": self.coef, "SE": self.se, "t": t, "p": p}, index=self.names)

    def intervals(self, level=0.95):
        """A confidence interval for every coefficient, as Interval objects."""
        cutoff = stats.t.ppf(1 - (1 - level) / 2, self.df_residual)
        return [estimation.Interval(b, b - cutoff * s, b + cutoff * s, level) for b, s in zip(self.coef, self.se)]

    def r_squared(self):
        """Share of the variation explained (eq. (11.7))."""
        return 1 - self.rss / np.sum((self.y - np.mean(self.y)) ** 2)

    def predict(self, x_new, interval="confidence", level=0.95):
        """Predictions for the rows of x_new, with a confidence interval for the
        mean line (eq. (11.8)) or a prediction interval for one new
        observation (interval="prediction", eq. (11.9))."""
        x_new = np.atleast_2d(np.asarray(x_new, dtype=float))
        fit = x_new @ self.coef
        spread = np.sum((x_new @ self.xtx_inverse) * x_new, axis=1)
        if interval == "prediction":
            spread = 1 + spread
        half = stats.t.ppf(1 - (1 - level) / 2, self.df_residual) * self.sigma * np.sqrt(spread)
        return pd.DataFrame({"fit": fit, "low": fit - half, "high": fit + half})

    def cooks_distance(self):
        """Influence of each point (eqs. (11.10)-(11.11))."""
        standardised = self.residuals / (self.sigma * np.sqrt(1 - self.leverage))
        return standardised ** 2 / self.p * self.leverage / (1 - self.leverage)

# %% [markdown]
# A few lines need a word. `self` is the model itself: `self.coef = ...`
# stores a result on it. `np.diag` takes the diagonal of a matrix. The
# leverage line computes $\mathbf x_i^\top(\mathbf X^\top\mathbf X)^{-1}\mathbf
# x_i$ for every row at once: multiply, then add along each row
# (`axis=1`). Now fit the model and compare with `statsmodels`:

# %%
model = LinearModel(X, y, ["intercept", "age", "sex"])
reference = smf.ols("expression ~ age + sex", people).fit()
comparison = model.table()
comparison["statsmodels estimate"] = reference.params.to_numpy()
comparison["statsmodels SE"] = reference.bse.to_numpy()
course.show_table(comparison, digits=4)

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ages = np.array([20, 70])
for sex, colour in [(0, "blue"), (1, "red")]:
    rows = people["sex"] == sex
    ax.scatter(people.loc[rows, "age"], people.loc[rows, "expression"], s=15, color=plots.PALETTE[colour],
               label=f"sex = {sex}")
    ax.plot(ages, model.coef[0] + model.coef[1] * ages + model.coef[2] * sex, color=plots.PALETTE[colour])
ax.set_xlabel("age")
ax.set_ylabel("expression")
ax.set_title(f"Common slope {model.coef[1]:.3f} per year; gap between the sexes {model.coef[2]:.2f}")
ax.legend()
course.show(fig, "two_lines")

# %% [markdown]
# **What you see.** Our class reproduces `statsmodels` to every digit. The
# fitted model is two parallel lines: the intercept places the blue line,
# the age coefficient is their common slope, and the sex coefficient is the
# vertical gap between them. That gap is the difference between the sexes
# **at the same age** (eq. (11.5a)):
#
# $$\beta_j = \mathbb{E}\big[y \mid x_j = v + 1,\ \mathbf{x}_{-j}\big] - \mathbb{E}\big[y \mid x_j = v,\ \mathbf{x}_{-j}\big]$$
#
# where $\mathbf x_{-j}$ are all the other predictors, held at the same
# values. If the two sexes had different ages, a simple difference of means
# would mix the sex effect with the age effect; the model separates them.
# That is what "adjusting for" a variable means.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.1", "11.2", "11.3", "11.5a")

# %% [markdown]
# ## 2. How sure are we of each coefficient?
#
# Each estimate would come out a little different in a new sample. Its
# variance follows from the same matrices (eq. (11.4)):
#
# $$\operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1}, \qquad \hat\sigma^2 = \frac{\|\mathbf{y}-\hat{\mathbf{y}}\|^2}{n-p}$$
#
# where $\|\mathbf y - \hat{\mathbf y}\|^2$ is the residual sum of squares
# and $n - p$ its [degrees of freedom](../../../glossary.md#degrees-of-freedom) (one is used up by every coefficient).
# The standard errors are the square roots of the diagonal. Each
# coefficient then gets a t statistic (eq. (11.5)):
#
# $$t_j = \frac{\hat\beta_j}{\widehat{\operatorname{SE}}(\hat\beta_j)} \ \sim\ t_{n-p} \quad\text{under } H_0:\beta_j = 0.$$
#
# A **coefficient plot** shows every estimate with its 95% interval: the
# library's interval plot from F5, fed by the model's `intervals()` method.

# %%
fig, ax = plt.subplots(figsize=(6, 2.6))
plots.interval_plot(ax, model.intervals()[1:], labels=model.names[1:], reference=0,
                    title="Coefficients with 95% intervals (intercept left out)")
ax.set_xlabel("change in expression")
course.show(fig, "coefficient_plot")

# %% [markdown]
# **What you see.** Both intervals sit clearly away from 0. The age
# interval is tiny because age is per *year* and spans 50 years; a
# coefficient's size depends on its units, so compare t values or
# standardised coefficients, not raw sizes, across predictors.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.4", "11.5")

# %% [markdown]
# ## 3. Is a bigger model better?
#
# Adding predictors always lowers the residual sum of squares, even when
# they are pure noise. Two ways to judge whether they really help. The
# **F test** compares a smaller model nested inside a bigger one (eq. (11.6)):
#
# $$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)} \ \sim\ F_{p_1-p_0,\; n-p_1}$$
#
# where model 0 has $p_0$ coefficients and residual sum of squares
# $\mathrm{RSS}_0$, and model 1 adds predictors to reach $p_1$: the drop in
# RSS per added coefficient, over the noise per remaining degree of freedom.
# $R^2$ is the share of the total variation the model explains, and the
# adjusted version charges for every coefficient (eq. (11.7)):
#
# $$R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \qquad R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}$$
#
# where TSS is the total sum of squares around $\bar y$.

# %%
# Saved in the course library as biostat/models.py
def nested_f_test(small, big):
    """F test of a LinearModel `small` nested inside a LinearModel `big`
    (eq. (11.6)). Returns F and its p-value."""
    added = big.p - small.p
    f = ((small.rss - big.rss) / added) / (big.rss / big.df_residual)
    return f, stats.f.sf(f, added, big.df_residual)

# %%
noise = rng.normal(0, 1, (n, 20))                      # 20 predictors that are pure noise
r2, r2_adjusted = [], []
for k in range(21):
    X_k = np.column_stack([X, noise[:, :k]])
    fit_k = LinearModel(X_k, y, [f"column {j}" for j in range(X_k.shape[1])])
    r2.append(fit_k.r_squared())
    r2_adjusted.append(1 - (fit_k.rss / fit_k.df_residual) / (np.sum((y - y.mean()) ** 2) / (n - 1)))

fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(r2, "o-", color=plots.PALETTE["red"], label="R^2")
ax.plot(r2_adjusted, "o-", color=plots.PALETTE["blue"], label="adjusted R^2")
ax.set_xlabel("pure-noise predictors added")
ax.set_ylabel("share of variation explained")
ax.set_title("R^2 rises with every useless predictor")
ax.legend()
course.show(fig, "r2_noise")

with_noise = LinearModel(np.column_stack([X, noise[:, :10]]), y, [f"column {j}" for j in range(13)])
f, p = nested_f_test(model, with_noise)
print(f"F test, do 10 noise predictors help? F = {f:.2f}, p = {p:.3f}")

# %% [markdown]
# **What you see.** $R^2$ climbs with every noise predictor; adjusted $R^2$
# stays flat or falls. The F test finds no evidence that the 10 noise
# predictors add anything. Neither number tells you how well the model
# predicts new data; that needs [cross-validation](../../../glossary.md#cross-validation) (Topic 31).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.6", "11.7")

# %% [markdown]
# ## 4. Where will the next sample land?
#
# Two different questions get two different intervals. *Where is the mean
# line?* (eq. (11.8)) and *where will one new person fall?* (eq. (11.9)):
#
# $$\hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}, \qquad \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}$$
#
# where $\mathbf x_0$ is the new row of predictors and $\hat y_0 = \mathbf
# x_0^\top\hat{\boldsymbol\beta}$ its prediction. The "1 +" adds one
# person's own noise, which no amount of data removes. The model's
# `predict` method computes both.

# %%
age_model = LinearModel(np.column_stack([np.ones(n), people["age"]]), y, ["intercept", "age"])
grid = np.linspace(15, 75, 100)
grid_rows = np.column_stack([np.ones(len(grid)), grid])
mean_band = age_model.predict(grid_rows, interval="confidence")
new_band = age_model.predict(grid_rows, interval="prediction")

fig, ax = plt.subplots()
ax.fill_between(grid, new_band["low"], new_band["high"], color=plots.PALETTE["orange"], alpha=0.2,
                label="95% prediction interval (one new person)")
ax.fill_between(grid, mean_band["low"], mean_band["high"], color=plots.PALETTE["blue"], alpha=0.35,
                label="95% confidence interval (the mean line)")
ax.plot(grid, mean_band["fit"], color=plots.PALETTE["blue"])
ax.scatter(people["age"], people["expression"], s=12, color="black")
ax.set_xlabel("age")
ax.set_ylabel("expression")
ax.set_title("The mean line is known well; one person is not")
ax.legend(loc="upper left", fontsize=8)
course.show(fig, "ci_vs_pi")

# %% [markdown]
# **What you see.** The confidence band is narrow and widens towards the
# ends, where there are fewer people to pin the line down. The prediction
# band is wide everywhere: with more data the confidence band would shrink
# towards the line, but the prediction band would only shrink towards
# $\pm 1.96\,\sigma$. For a statement about one new patient or sample, use
# the prediction interval.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.8", "11.9")

# %% [markdown]
# ## 5. Points that pull, and predictors that compete
#
# Least squares lets every point pull on the line, and some pull much
# harder. A point's **leverage** measures how unusual its predictors are;
# its standardised residual how far it lies from the line (eq. (11.10)):
#
# $$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i, \qquad r_i = \frac{e_i}{\hat\sigma\sqrt{1-h_{ii}}}$$
#
# where $h_{ii}$ is the $i$-th diagonal entry of the hat matrix and $e_i$ the
# residual. **Cook's distance** combines the two into one influence number
# (eq. (11.11)):
#
# $$D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}$$
#
# A point is influential only when it is both unusual in $x$ and off the
# line. Predictors can also compete with each other: when one is nearly a
# copy of another, the data cannot tell them apart and both standard errors
# blow up by the **variance inflation factor** (eq. (11.12)):
#
# $$\mathrm{VIF}_j = \frac{1}{1 - R_j^2}$$
#
# where $R_j^2$ is the $R^2$ of predictor $j$ regressed on all the others.

# %%
# Saved in the course library as biostat/models.py
def variance_inflation(X, names):
    """VIF of each predictor (eq. (11.12)): 1 / (1 - R^2), where R^2 comes
    from regressing that column of X on all the others. Column 0 of X must be
    the intercept, which gets no VIF."""
    X = np.asarray(X, dtype=float)
    vif = {}
    for j in range(1, X.shape[1]):
        others = np.delete(X, j, axis=1)
        vif[names[j]] = float(1 / (1 - LinearModel(others, X[:, j], ["?"] * others.shape[1]).r_squared()))
    return vif

# %% [markdown]
# `np.delete(X, j, axis=1)` drops column $j$. One person aged 120 with a
# low value is added to the age-only data, and the fit is redone:

# %%
ages_plus = np.r_[people["age"], 120]
y_plus = np.r_[y, 5.0]
X_plus = np.column_stack([np.ones(n + 1), ages_plus])
pulled = LinearModel(X_plus, y_plus, ["intercept", "age"])
cooks = pulled.cooks_distance()
print(f"new point: leverage {pulled.leverage[-1]:.2f} (flag above 2p/n = {2 * 2 / (n + 1):.2f}), "
      f"Cook's D {cooks[-1]:.2f} (flag above 4/n = {4 / (n + 1):.2f})")
print(f"slope without the point {age_model.coef[1]:.4f}, with it {pulled.coef[1]:.4f}")

fig, (left, middle, right) = plt.subplots(1, 3, figsize=(14, 3.8))
bubbles = left.scatter(ages_plus, y_plus, c=cooks, cmap="viridis", s=20 + 300 * cooks / cooks.max())
span = np.array([15, 125])
left.plot(span, age_model.coef[0] + age_model.coef[1] * span, linestyle="--", color=plots.PALETTE["grey"],
          label="without the point")
left.plot(span, pulled.coef[0] + pulled.coef[1] * span, color=plots.PALETTE["red"], label="with it")
plt.colorbar(bubbles, ax=left, label="Cook's distance")
left.set_xlabel("age")
left.set_ylabel("expression")
left.set_title("One far point drags the line")
left.legend(fontsize=8)
middle.scatter(model.fitted, model.residuals, s=14, color=plots.PALETTE["blue"])
middle.axhline(0, color="black", linewidth=0.8)
middle.set_xlabel("fitted value")
middle.set_ylabel("residual")
middle.set_title("Residuals vs fitted: no pattern, good")
plots.qq_normal(right, model.residuals, title="Residuals vs the normal: on the line, good")
course.show(fig, "influence_and_diagnostics")

near_copy = people["age"] + rng.normal(0, 1, n)          # a second "age" measured with a little error
X_collinear = np.column_stack([X, near_copy])
print("VIF with a near-copy of age:", {k: round(v, 1) for k, v in variance_inflation(X_collinear, ["intercept", "age", "sex", "age again"]).items()})
print("VIF without it:             ", {k: round(v, 1) for k, v in variance_inflation(X, ["intercept", "age", "sex"]).items()})

# %% [markdown]
# **What you see.** The added person has enormous leverage and a large
# residual, so a large Cook's distance, and drags the slope down. The two
# right panels are the standard checks for the main model: residuals
# scattered evenly around 0 with no curve or funnel, and residual
# [quantiles](../../../glossary.md#quantile) on the line of the normal QQ plot (F3). Adding a near-copy of
# age makes both age VIFs well above 100: each standard error grows by
# the square root of that, more than 10-fold, because the data cannot tell
# the two columns apart. The VIFs without the copy are about 1.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.10", "11.11", "11.12")

# %% [markdown]
# ## 6. Curves with a linear model: splines
#
# A linear model is linear in the *coefficients*, not in $x$. Give it a set
# of fixed curves of $x$ as its predictors and it can follow any smooth
# shape (eq. (11.13)):
#
# $$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x)$$
#
# where $B_1, \dots, B_K$ are the **basis functions**: here B-splines, small
# smooth bumps, each living on a stretch of the $x$ range between
# neighbouring **knots**. Each coefficient scales one bump, and the fitted
# curve is the sum of the scaled bumps. More knots, more flexibility.
# `scipy.interpolate.BSpline.design_matrix` builds them; the library function
# fixes the knots once, so new $x$ values (a plotting grid) get the same
# bumps.

# %%
# Saved in the course library as biostat/models.py
def spline_basis(x, lower, upper, n_knots=5, degree=3):
    """Cubic B-spline basis functions B_k(x) (eq. (11.13)) with n_knots knots
    evenly spaced from lower to upper (x must lie in that range). Returns a
    matrix with one column per basis function; the columns add up to 1."""
    from scipy.interpolate import BSpline
    inner = np.linspace(lower, upper, n_knots)
    knots = np.r_[[lower] * degree, inner, [upper] * degree]
    return BSpline.design_matrix(np.asarray(x, dtype=float), knots, degree).toarray()

# %% [markdown]
# Because the basis columns always add up to 1, they already contain the
# intercept, so the model uses all but the first next to the column of 1s.
# The data: a dose-response curve that rises in an S-shape.

# %%
dose = rng.uniform(0, 10, 120)
response = 10 / (1 + np.exp(-(dose - 5))) + rng.normal(0, 0.8, 120)
basis = spline_basis(dose, 0, 10)
spline_model = LinearModel(np.column_stack([np.ones(120), basis[:, 1:]]), response,
                           ["intercept"] + [f"B{k}" for k in range(2, basis.shape[1] + 1)])
line_model = LinearModel(np.column_stack([np.ones(120), dose]), response, ["intercept", "dose"])

doses = np.linspace(0, 10, 200)
grid_basis = spline_basis(doses, 0, 10)
grid_rows = np.column_stack([np.ones(200), grid_basis[:, 1:]])
fig, (top, bottom) = plt.subplots(2, 1, figsize=(7, 6), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
top.scatter(dose, response, s=10, color=plots.PALETTE["grey"])
top.plot(doses, line_model.coef[0] + line_model.coef[1] * doses, color=plots.PALETTE["red"],
         label=f"straight line (R^2 {line_model.r_squared():.2f})")
top.plot(doses, grid_rows @ spline_model.coef, color=plots.PALETTE["blue"], linewidth=2,
         label=f"spline, {basis.shape[1]} basis functions (R^2 {spline_model.r_squared():.2f})")
top.set_ylabel("response")
top.set_title("Linear in the coefficients, curved in dose")
top.legend(fontsize=8)
scaled = grid_basis[:, 1:] * spline_model.coef[1:]
for k in range(scaled.shape[1]):
    bottom.plot(doses, scaled[:, k], color=plots.PALETTE["orange"])
bottom.axhline(0, color="black", linewidth=0.8)
bottom.set_xlabel("dose")
bottom.set_ylabel("coefficient x bump")
bottom.set_title("The spline is the intercept plus these scaled bumps")
course.show(fig, "spline")

# %% [markdown]
# **What you see.** The straight line misses the S-shape at both ends; the
# spline follows it. Below, each orange curve is one basis function times
# its coefficient: added together, plus the intercept, they make the blue
# curve. It is still an ordinary linear model, so every tool above
# (standard errors, F tests, prediction intervals) works on it unchanged.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("11.13")

# %% [markdown]
# ## Problems

# %% [markdown]
# ## Problem 1: The hat matrix
#
# **Your task.** Build $\mathbf H = \mathbf X(\mathbf X^\top\mathbf
# X)^{-1}\mathbf X^\top$ for the section 1 data. Check that $\mathbf H\mathbf
# y$ equals the fitted values and that the leverages $h_{ii}$ (its diagonal)
# add up to $p = 3$.
#
# **What you should see.** `True`, and a sum of 3.000.

# %%
with exercise():
    H = X @ np.linalg.inv(X.T @ X) @ ___
    print("Hy equals the fitted values:", np.allclose(H @ y, model.fitted))
    print(f"sum of the leverages: {np.trace(___):.3f}")
## SOLUTION (uncomment to check)
# H = X @ np.linalg.inv(X.T @ X) @ X.T
# print("Hy equals the fitted values:", np.allclose(H @ y, model.fitted))
# print(f"sum of the leverages: {np.trace(H):.3f}")

# %% [markdown]
# **Explanation.** $\mathbf H$ projects $\mathbf y$ onto the columns of
# $\mathbf X$ (Topic 16). The trace (the sum of the diagonal) of a
# projection is the number of dimensions it projects onto: $p$, the number
# of coefficients. So the average leverage is $p/n$, which is why $2p/n$ is
# the usual flag.

# %% [markdown]
# ## Problem 2: Do prediction intervals cover new people?
#
# **Your task.** Simulate 1,000 new people aged 50 from the true model of
# section 1 (sex at random). Count how often they fall inside the 95%
# prediction interval of `age_model`, and inside the [confidence interval](../../../glossary.md#confidence-interval).
#
# **What you should see.** At least 95% inside the prediction interval, and
# only about a quarter inside the confidence interval.

# %%
with exercise():
    at_50 = np.array([[1, 50]])
    pi = age_model.predict(at_50, interval="prediction").iloc[0]
    ci = age_model.predict(at_50, interval=___).iloc[0]
    new_people = 5 + 0.04 * 50 + 0.8 * rng.integers(0, 2, 1000) + rng.normal(0, 0.7, 1000)
    print(f"inside the prediction interval: {np.mean((new_people > pi['low']) & (new_people < pi['high'])):.3f}")
    print(f"inside the confidence interval: {np.mean((new_people > ci['low']) & (new_people < ___)):.3f}")
## SOLUTION (uncomment to check)
# at_50 = np.array([[1, 50]])
# pi = age_model.predict(at_50, interval="prediction").iloc[0]
# ci = age_model.predict(at_50, interval="confidence").iloc[0]
# new_people = 5 + 0.04 * 50 + 0.8 * rng.integers(0, 2, 1000) + rng.normal(0, 0.7, 1000)
# print(f"inside the prediction interval: {np.mean((new_people > pi['low']) & (new_people < pi['high'])):.3f}")
# print(f"inside the confidence interval: {np.mean((new_people > ci['low']) & (new_people < ci['high'])):.3f}")

# %% [markdown]
# **Explanation.** The confidence interval is about where the *mean* of
# 50-year-olds lies, and covers individuals poorly. The age-only model
# leaves sex out, so its residual SD absorbs the sex difference; the
# prediction interval is correspondingly wider, and still covers at least 95%.

# %% [markdown]
# ## Problem 3: Two measures of the same thing
#
# **Your task.** A lab records both body weight and lean mass, which track
# each other closely. Make `lean = 0.8 * weight + noise` with noise SD 0.5,
# put both in one [design matrix](../../../glossary.md#design-matrix), and compute their VIFs with
# `variance_inflation`.
#
# **What you should see.** VIFs above 20 for both columns.

# %%
with exercise():
    weight = rng.normal(25, 3, 100)
    lean = 0.8 * weight + rng.normal(0, ___, 100)
    X_body = np.column_stack([np.ones(100), weight, lean])
    print({k: round(v, 1) for k, v in variance_inflation(X_body, ["intercept", "weight", ___]).items()})
## SOLUTION (uncomment to check)
# weight = rng.normal(25, 3, 100)
# lean = 0.8 * weight + rng.normal(0, 0.5, 100)
# X_body = np.column_stack([np.ones(100), weight, lean])
# print({k: round(v, 1) for k, v in variance_inflation(X_body, ["intercept", "weight", "lean"]).items()})

# %% [markdown]
# **Explanation.** Lean mass is 0.8 times weight (SD 2.4) plus noise of SD
# 0.5, so weight explains about 96% of its variance: $R^2 \approx 0.96$ and
# $\mathrm{VIF} \approx 1/(1 - 0.96) \approx 24$ (above 5 is a warning, above
# 10 serious). Put both in a model and neither coefficient is well
# determined; use one, or a combination such as their ratio.

# %% [markdown]
# ## What to take away
#
# 1. A linear model is $\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon$;
#    least squares gives $\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$,
#    and every coefficient is an effect with the other predictors held fixed.
# 2. Standard errors come from $\hat\sigma^2(\mathbf X^\top\mathbf X)^{-1}$; show them
#    in a coefficient plot.
# 3. $R^2$ always rises; compare nested models with the F test.
# 4. Confidence intervals are for the mean line, prediction intervals for one
#    new observation.
# 5. Check residuals, leverage, Cook's distance and VIFs; splines give curves
#    without leaving the linear model.
#
# **Next:** [Module 12 ANOVA and contrasts](12_anova_and_contrasts.ipynb).
