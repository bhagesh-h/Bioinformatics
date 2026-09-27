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
# # Module 14: Mixed, multilevel, and repeated-measures models
#
# **Curriculum link:** `stats.md` -> Topic 14, equations (14.1)-(14.8)
# ([Topic 14](../../../stats.md#topic-14-mixed-multilevel-and-repeated-measures-models))
# **Assumes:** `01`, `11`, `13`.
#
# **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the [mixed model](../../../glossary.md#mixed-model) and its [covariance](../../../glossary.md#covariance), eqs. (14.1)-(14.3) | `smf.mixedlm("y ~ x", d, groups="donor")` |
# | three analyses of clustered data: wrong, crude, correct | |
# | partial pooling ([shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes)) of cluster effects, eqs. (14.5)-(14.6) | |
# | random slopes for repeated measures | `re_formula="~time"` |
# | GEE and the sandwich, eq. (14.8) | `smf.gee` |
#
# **Where this fits.** Modules 11-13 assumed [independent observations](../../../glossary.md#independence-of-observations);
# repeated measures, donors with many cells and batches break that. Mixed
# models add [random effects](../../../glossary.md#fixed-and-random-effects), the formal fix for the [pseudoreplication](../../../glossary.md#pseudoreplication) of
# Module 01. Module 15 deals with values that are missing or [censored](../../../glossary.md#censoring).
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
import sys, pathlib, warnings
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm
import statsmodels.formula.api as smf
warnings.filterwarnings("ignore")          # mixed-model convergence chatter

OUT = setup("14_mixed_models")
rng = np.random.default_rng(14)

# %% [markdown]
# ## 1. The model
#
# (eqs. (14.1)-(14.3)):
#
# $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{Z}\mathbf{b} + \boldsymbol\varepsilon, \quad \mathbf{b}\sim\mathcal{N}(\mathbf{0},\mathbf{G}), \quad \operatorname{Var}(\mathbf{y}) = \mathbf{Z}\mathbf{G}\mathbf{Z}^\top + \mathbf{R}, \qquad \rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}$$
#
# where $\mathbf X\boldsymbol\beta$ are the fixed effects (the population
# question), $\mathbf b$ the random effects (one per donor, [variance](../../../glossary.md#variance)
# $\sigma_b^2$), $\mathbf Z$ says which donor each row belongs to, $\mathbf R =
# \sigma_e^2\mathbf I$ the residual covariance and $\rho$ the [ICC](../../../glossary.md#intraclass-correlation). Rows from the
# same donor share $b$, so they are correlated.
#
# **What this cell does.** Simulates 6 donors per condition x 30 cells, a true
# condition effect of 0.5 and donor SD 0.6, then analyses it three ways: all
# cells as independent (wrong), donor means (crude but valid), and a random
# intercept model. **Output:** a table and a figure.

# %%
n_d, m = 12, 30
donor = np.repeat(np.arange(n_d), m); cond = (donor >= 6).astype(int)
b = rng.normal(0, 0.6, n_d)
d = pd.DataFrame({"donor": donor, "cond": cond, "y": 0.5 * cond + b[donor] + rng.normal(0, 1, n_d * m)})
naive = smf.ols("y ~ cond", d).fit()
means = d.groupby("donor").agg(y=("y", "mean"), cond=("cond", "first"))
crude = smf.ols("y ~ cond", means).fit()
mixed = smf.mixedlm("y ~ cond", d, groups=d["donor"]).fit()
show_table(pd.DataFrame({"analysis": ["cells as independent (wrong)", "donor means (t-test)", "random intercept"],
                         "estimate": [naive.params["cond"], crude.params["cond"], mixed.params["cond"]],
                         "SE": [naive.bse["cond"], crude.bse["cond"], mixed.bse["cond"]],
                         "p": [naive.pvalues["cond"], crude.pvalues["cond"], mixed.pvalues["cond"]]}), digits=4)
sb2 = mixed.cov_re.iloc[0, 0]; se2 = mixed.scale
print(f"variance components: donor {sb2:.3f}, residual {se2:.3f}, ICC {sb2 / (sb2 + se2):.3f}")
fig, ax = plt.subplots()
for dn in range(n_d):
    yy = d.y[d.donor == dn]
    ax.scatter(np.full(m, dn) + rng.uniform(-0.25, 0.25, m), yy, s=5, alpha=0.4, color=COLORS["red"] if dn >= 6 else COLORS["blue"])
    ax.plot([dn - 0.35, dn + 0.35], [yy.mean()] * 2, color="black", lw=2)
ax.set_xlabel("donor (blue = control, red = treated)"); ax.set_ylabel("cell value")
ax.set_title("12 donors, 360 cells: the donors carry the information")
show(fig, "clustered_data")

# %% [markdown]
# **What you see.** All three estimate about 0.5, but the naive SE is far too
# small (360 "independent" cells). The donor-means [t-test](../../../glossary.md#t-test) and the mixed model
# agree on a realistic SE. (The R [p-value](../../../glossary.md#p-value) uses 10 [degrees of freedom](../../../glossary.md#degrees-of-freedom), the number
# of donors minus 2; `lmerTest` or Kenward-Roger would give the same.)
#
# ## 2. Partial pooling
#
# The predicted donor effect is shrunk toward 0 (eqs. (14.5)-(14.6)):
#
# $$\hat{b}_j = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}\;\big(\bar{y}_j - \mathbf{x}_j^\top\hat{\boldsymbol\beta}\big)$$
#
# where $n_j$ is the number of observations of donor $j$, and the fraction in
# front (between 0 and 1) says how much of the raw deviation is kept.
#
# **What this cell does.** Gives donors very different numbers of cells (2 to
# 80), fits the random-intercept model, and plots the raw donor deviations
# against the shrunken ones. **Output:** a figure.

# %%
nj = np.array([2, 3, 5, 8, 12, 20, 40, 80, 2, 4, 30, 60])
don2 = np.repeat(np.arange(12), nj); b2 = rng.normal(0, 0.5, 12)
d2 = pd.DataFrame({"donor": don2, "y": b2[don2] + rng.normal(0, 1.5, don2.size)})
m2 = smf.mixedlm("y ~ 1", d2, groups=d2["donor"]).fit()
raw = d2.groupby("donor").y.mean() - m2.params["Intercept"]
blup = pd.Series({k: v.iloc[0] for k, v in m2.random_effects.items()})
fig, ax = plt.subplots()
for j in range(12):
    ax.annotate("", xy=(nj[j], blup[j]), xytext=(nj[j], raw[j]), arrowprops=dict(arrowstyle="->", color=COLORS["grey"]))
ax.scatter(nj, raw, color=COLORS["red"], label="raw donor mean - overall"); ax.scatter(nj, blup, color=COLORS["blue"], label="shrunken (BLUP)")
ax.axhline(0, color="black"); ax.set_xscale("log"); ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.set_xlabel("cells from this donor"); ax.set_ylabel("donor deviation"); ax.legend()
ax.set_title("Donors with few cells are pulled hardest toward the mean")
show(fig, "partial_pooling")

# %% [markdown]
# **What you see.** Donors with 2 or 3 cells are shrunk strongly (their means are
# mostly noise); donors with 60-80 cells keep their raw value. This is empirical
# Bayes (Module 33) and the mechanism by which limma borrows strength across
# genes.
#
# ## 3. Random slopes for repeated measures
#
# Each subject may have its own trajectory over time (Topic 28, eqs.
# (28.1)-(28.2)): $y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i}) t_{ij} + \varepsilon_{ij}$,
# where $b_{0i}$ and $b_{1i}$ are subject $i$'s deviations in intercept and slope.
#
# **What this cell does.** 20 subjects x 6 visits with random slopes; compares the
# SE of the average slope from a random-intercept-only model and from a
# random-slope model. **Output:** a table and a spaghetti plot.

# %%
S, T = 20, 6
subj = np.repeat(np.arange(S), T); time = np.tile(np.arange(T), S)
b0 = rng.normal(0, 1, S); b1 = rng.normal(0, 0.4, S)
dl = pd.DataFrame({"subj": subj, "time": time, "y": 5 + b0[subj] + (0.3 + b1[subj]) * time + rng.normal(0, 0.5, S * T)})
ri = smf.mixedlm("y ~ time", dl, groups=dl["subj"]).fit()
rs = smf.mixedlm("y ~ time", dl, groups=dl["subj"], re_formula="~time").fit()
show_table(pd.DataFrame({"model": ["random intercept", "random intercept + slope"],
                         "slope": [ri.params["time"], rs.params["time"]], "SE": [ri.bse["time"], rs.bse["time"]]}), digits=4)
fig, ax = plt.subplots()
for s in range(S):
    q = dl[dl.subj == s]; ax.plot(q.time, q.y, color=COLORS["grey"], alpha=0.6)
ax.plot(np.arange(T), rs.params["Intercept"] + rs.params["time"] * np.arange(T), color=COLORS["red"], lw=3, label="population slope")
ax.set_xlabel("visit"); ax.set_ylabel("y"); ax.legend(); ax.set_title("Each subject has its own slope")
show(fig, "random_slopes")

# %% [markdown]
# **What you see.** Ignoring the random slopes makes the SE of the average slope
# too small (the subjects' slopes genuinely vary). Include random slopes for
# any effect that varies across subjects and is tested.
#
# ## 4. GEE and the sandwich estimator
#
# GEE models only the mean and uses the sandwich for SEs (eq. (14.8)):
#
# $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \mathbf{A}^{-1}\Big(\sum_{j=1}^{J}\mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{e}_j\mathbf{e}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j\Big)\mathbf{A}^{-1}$$
#
# where $J$ is the number of clusters, $\mathbf e_j$ their [residuals](../../../glossary.md#residual), $\mathbf V_j$
# the working covariance and $\mathbf D_j$ the derivatives of the mean. It is
# robust to a wrong working covariance but needs **many clusters**.
#
# **What this cell does.** Estimates the false positive rate of GEE (exchangeable
# working [correlation](../../../glossary.md#correlation)) with 6 and with 40 clusters under the null.

# %%
def gee_fpr(n_clusters, reps=300):
    hits = 0
    for _ in range(reps):
        cl = np.repeat(np.arange(n_clusters), 10); x = (cl % 2).astype(float)
        yy = rng.normal(0, 1, n_clusters)[cl] + rng.normal(0, 1, cl.size)
        g = smf.gee("y ~ x", "cl", pd.DataFrame({"y": yy, "x": x, "cl": cl}), cov_struct=sm.cov_struct.Exchangeable()).fit()
        hits += g.pvalues["x"] < 0.05
    return hits / reps
show_table(pd.DataFrame({"clusters": [6, 40], "GEE false positive rate": [gee_fpr(6), gee_fpr(40)]}))

# %% [markdown]
# **What you see.** With 6 clusters the sandwich-based test rejects far more than
# 5%; with 40 it is close. With few donors prefer a mixed model (or donor means).
#
# %% [markdown]
# **What this cell does.** Draws the false positive rate of the cluster-robust
# (sandwich) test with 6 and with 40 clusters. **Output:** a figure.

# %%
gee_rates = [gee_fpr(6, 150), gee_fpr(40, 150)]
fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(["6 clusters", "40 clusters"], gee_rates, color=[COLORS["red"], COLORS["blue"]]); ax.axhline(0.05, ls="--", color="black")
ax.set_ylabel("false positive rate"); ax.set_title("Sandwich SEs need many clusters (150 runs each)")
show(fig, "gee_clusters")

# %% [markdown]
# **What you see.** With 6 clusters the robust [standard error](../../../glossary.md#standard-error) is itself too
# uncertain and the test rejects well above 5%; with 40 clusters it is close
# to 5%. (A fresh, smaller simulation than the table above, so the numbers
# differ slightly.)
#
# # Problems
#
# ## Problem 1: The ICC from variance components
#
# **Your task.** From the section 1 fit, compute the ICC and the [design effect](../../../glossary.md#design-effect)
# $1 + (m - 1)\rho$ with $m = 30$ cells per donor.
#
# **What you should see.** An ICC around 0.25 and a design effect around 8: the
# naive SE was too small by about $\sqrt 8 \approx 2.9$.

# %%
with exercise():
    icc = sb2 / (sb2 + ___)
    de = 1 + (m - 1) * ___
    print(f"ICC {icc:.3f}; design effect {de:.1f}; naive SE too small by {np.sqrt(de):.2f}; observed ratio {mixed.bse['cond'] / naive.bse['cond']:.2f}")
## SOLUTION (uncomment to check)
# icc = sb2 / (sb2 + se2)
# de = 1 + (m - 1) * icc
# print(f"ICC {icc:.3f}; design effect {de:.1f}; naive SE too small by {np.sqrt(de):.2f}; observed ratio {mixed.bse['cond'] / naive.bse['cond']:.2f}")

# %% [markdown]
# **Explanation.** The mixed model's SE and the design effect tell the same story
# as Module 01.
#
# ## Problem 2: Shrinkage factor by hand
#
# **Your task.** With $\sigma_b^2 = 0.25$ and $\sigma_e^2 = 2.25$, compute the
# shrinkage factor $\sigma_b^2/(\sigma_b^2 + \sigma_e^2/n_j)$ for $n_j$ = 2, 10, 80.
#
# **What you should see.** About 0.18, 0.53 and 0.90.

# %%
with exercise():
    for nj_ in [2, 10, 80]:
        print(f"n_j = {nj_}: factor {0.25 / (0.25 + 2.25 / ___):.2f}")
## SOLUTION (uncomment to check)
# for nj_ in [2, 10, 80]:
#     print(f"n_j = {nj_}: factor {0.25 / (0.25 + 2.25 / nj_):.2f}")

# %% [markdown]
# **Explanation.** The factor is the reliability of a donor's mean: little data,
# little trust.
#
# ## What to take away
#
# 1. Mixed models give valid SEs for clustered data; naive cell-level SEs do not.
# 2. Donor means ([pseudobulk](../../../glossary.md#pseudobulk)) are a simple, valid alternative for balanced designs.
# 3. Random effects are shrunk toward the mean in proportion to their noise.
# 4. Add random slopes for effects that vary across subjects.
# 5. GEE/sandwich needs many clusters.
#
# **Next:** [Module 15](15_missing_data_and_censoring.ipynb).
