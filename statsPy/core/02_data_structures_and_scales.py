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
# # Module 02: Data structures and measurement scales
#
# **Curriculum link:** `stats.md` -> Topic 2, equations (2.1)-(2.7)
# ([Topic 2](../../../stats.md#topic-2-data-structures-and-measurement-scales))
# **Assumes:** `01`, `F3`.
#
# **Next:** [Module 03 Exploratory data analysis](03_exploratory_data_analysis.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the assay triple (counts + sample table + feature table) and eq. (2.1) | tables with row/column names (`DataFrame.index`) |
# | support (the set of possible values) decides the model | |
# | [log transform](../../../glossary.md#log-transform) with a pseudocount and its [variance](../../../glossary.md#variance), eqs. (2.2)-(2.3) | the delta method checked by simulation |
# | [beta and M-values](../../../glossary.md#beta-value-and-m-value), eq. (2.4); arcsinh, eq. (2.5) | vectorised transforms |
# | [compositional](../../../glossary.md#compositional-data) closure, eqs. (2.6)-(2.7) | row sums and proportions |
#
# **Where this fits.** Module 01 defined what we want to estimate; here we
# look at how the data arrive: scales of measurement, the assay and sample-
# table layout of omics data, and transformations such as the log. Module 03
# then explores those data before any test.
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

OUT = setup("02_data_structures_and_scales")
rng = np.random.default_rng(11)

# %% [markdown]
# ## 1. The assay triple and the alignment contract
#
# Omics data come as three tables: the **assay** $\mathbf Y$ (features x samples,
# e.g. genes x samples of counts), the **sample table** $\mathbf C$ (one row per
# sample: condition, batch, donor) and the **feature table** $\mathbf R$ (one row
# per gene). They must line up (eq. (2.1)):
#
# $$\text{colnames}(\mathbf{Y}) = \text{rownames}(\mathbf{C}), \qquad \text{rownames}(\mathbf{Y}) = \text{rownames}(\mathbf{R})$$
#
# where colnames/rownames are the column and row names. If someone sorts the
# sample table without reordering the assay, every label attaches to the wrong
# sample and the code still runs.
#
# **What this cell does.** Builds a 6-gene x 8-sample count table with its sample
# table, checks the contract, then sorts the sample table the way a spreadsheet
# user might and checks again. **Output:** the tables and TRUE/FALSE checks.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `pd.DataFrame(values, index=rows, columns=cols)` | `matrix(values, dimnames = list(rows, cols))` | a table with row and column names |
# | `a.columns.equals(b.index)` | `identical(colnames(a), rownames(b))` | are the names identical and in the same order? |
# | `df.sort_values("condition")` | `df[order(df$condition), ]` | reorder rows |

# %%
genes = [f"GENE{i}" for i in range(6)]; samples = [f"S{i}" for i in range(8)]
Y = pd.DataFrame(rng.poisson(50, (6, 8)), index=genes, columns=samples)
C = pd.DataFrame({"condition": ["ctrl"] * 4 + ["trt"] * 4, "batch": ["b1", "b1", "b2", "b2"] * 2}, index=samples)
print(Y); print(C.T)
print("\ncontract holds:", Y.columns.equals(C.index))
C_sorted = C.sort_values("batch")                     # the classic spreadsheet accident
print("after sorting the sample table by batch:", Y.columns.equals(C_sorted.index))
print("the label now attached to S2:", C_sorted["condition"].iloc[2], " (true label:", C.loc["S2", "condition"], ")")

# %% [markdown]
# **What you see.** After sorting, the check fails and sample S2 would be
# analysed with a wrong label. Always match by **name**, never by position
# (`C.loc[Y.columns]`), and assert the contract after every
# subset. Bioconductor's `SummarizedExperiment` does this for you.
#
# **What this cell does.** Draws the assay matrix (log2(count + 1), genes as
# rows, samples as columns) as a heatmap, with the sample table's condition
# drawn as a colour strip underneath, aligned sample by sample. **Input:** the
# assay and sample table built above. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(7, 3.4), gridspec_kw={}, nrows=2, sharex=True, height_ratios=[4, 1])
ax[0].imshow(np.log2(Y.values + 1), aspect="auto", cmap="viridis"); ax[0].set_yticks(range(6), genes)
ax[0].set_title("assay Y (log2 counts): genes x samples"); ax[0].grid(False)
ax[1].imshow([[0 if c == "ctrl" else 1 for c in C["condition"]]], aspect="auto", cmap="coolwarm")
ax[1].set_yticks([0], ["condition"]); ax[1].set_xticks(range(8), samples); ax[1].grid(False)
show(fig, "assay_triple")

# %% [markdown]
# **What you see.** The heatmap and the annotation strip share the sample axis:
# that alignment is what eq. (2.1) guarantees.
#
# ## 2. Support decides the model
#
# The **support** is the set of values a variable can take, and it points to the
# natural model:
#
# | Measurement | Support | Natural model |
# |---|---|---|
# | read counts | $0, 1, 2, \dots$ | [Poisson](../../../glossary.md#poisson-distribution) / [negative binomial](../../../glossary.md#negative-binomial-distribution) (F3) |
# | methylated reads out of total | $0, \dots, N$ | [binomial](../../../glossary.md#binomial-distribution) / [beta-binomial](../../../glossary.md#beta-binomial-distribution) |
# | log intensity | any real number | normal ([linear model](../../../glossary.md#linear-regression)) |
# | proportion of a cell type | $(0, 1)$, summing to 1 | compositional (Topic 26) |
# | time to event | $[0, \infty)$ with [censoring](../../../glossary.md#censoring) | survival (Topic 28) |
#
# A transformation moves data to a scale where a simpler model works; it also
# changes what the numbers mean.
#
# %% [markdown]
# **What this cell does.** Simulates one example of each kind of measurement
# in the table and draws its distribution: counts, methylated reads out of a
# total, log intensities, cell-type proportions, and times to an event with
# censoring. **Output:** a five-panel figure.

# %%
fig, axs = plt.subplots(1, 5, figsize=(14, 2.8))
cnt = rng.negative_binomial(2, 2 / (2 + 8), 2000); axs[0].hist(cnt, bins=range(0, 45), color=COLORS["blue"]); axs[0].set_title("counts: 0, 1, 2, ...")
tot = rng.integers(5, 40, 2000); meth = rng.binomial(tot, rng.beta(6, 4, 2000))
axs[1].hist(meth / tot, bins=30, color=COLORS["green"]); axs[1].set_title("methylated / total: 0 to 1")
axs[2].hist(rng.normal(8, 1.5, 2000), bins=40, color=COLORS["orange"]); axs[2].set_title("log intensity: any real")
props = rng.dirichlet([4, 3, 2], 12); b0 = np.zeros(12)
for k, col in enumerate(["blue", "red", "green"]):
    axs[3].bar(range(12), props[:, k], bottom=b0, color=COLORS[col]); b0 += props[:, k]
axs[3].set_title("proportions: sum to 1")
tt_ = rng.exponential(5, 400); cc_ = rng.uniform(0, 8, 400)
axs[4].hist([np.minimum(tt_, cc_)[tt_ <= cc_], np.minimum(tt_, cc_)[tt_ > cc_]], bins=25, stacked=True, color=[COLORS["purple"], COLORS["grey"]], label=["event", "censored"])
axs[4].set_title("time to event, censored"); axs[4].legend(fontsize=7)
show(fig, "supports")

# %% [markdown]
# **What you see.** Each shape is fixed by its support: counts pile up at
# small whole numbers with a long right tail; proportions live between 0 and
# 1; log intensities are roughly bell-shaped; compositions always sum to 1;
# and censored times stop early. Each needs the model in the table.
#
# ## 3. Log with a pseudocount
#
# Counts are multiplicative and can be 0, so we use (eqs. (2.2)-(2.3))
#
# $$y \mapsto \log_2(y + c), \qquad \operatorname{Var}\big[\log_2(Y + c)\big] \approx \frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu + c)^2}$$
#
# where $c > 0$ is the pseudocount, $\mu$ the mean count and $\phi$ the NB
# [dispersion](../../../glossary.md#dispersion); the approximation is the **delta method** (Topic 5, eq. (5.9)):
# variance of a transformed variable = (slope of the transform)$^2$ x variance.
#
# **What this cell does.** For NB counts with $\phi = 0.1$ at several means, it
# compares the simulated variance of $\log_2(Y + c)$ with eq. (2.3) for
# $c = 1$ and $c = 0.1$, and plots the variance against the mean.
# **Output:** a table and a figure.

# %%
phi = 0.1
rows = []
for mu in [1, 5, 20, 100, 1000]:
    y = rng.poisson(rng.gamma(1 / phi, mu * phi, 200_000))
    for c in [1, 0.1]:
        rows.append({"mean mu": mu, "pseudocount c": c, "simulated Var": np.log2(y + c).var(),
                     "eq. (2.3)": (mu + phi * mu ** 2) / ((mu + c) ** 2 * np.log(2) ** 2)})
logvar = pd.DataFrame(rows)
show_table(logvar)
fig, ax = plt.subplots()
for c, col in [(1, "blue"), (0.1, "red")]:
    d_ = logvar[logvar["pseudocount c"] == c]
    ax.plot(d_["mean mu"], d_["simulated Var"], "o-", color=COLORS[col], label=f"simulated, c = {c}")
    ax.plot(d_["mean mu"], d_["eq. (2.3)"], "x--", color=COLORS[col], label=f"eq. (2.3), c = {c}")
ax.axhline(phi / np.log(2) ** 2, color="black", ls=":", label="floor phi/(ln 2)^2")
ax.set_xscale("log"); ax.set_xlabel("mean count"); ax.set_ylabel("variance of log2(y + c)"); ax.legend(fontsize=8)
ax.set_title("Low counts are noisy on the log scale; c controls how noisy")
show(fig, "log_variance")

# %% [markdown]
# **What you see.** At high counts both agree and settle at the biological floor
# $\phi/(\ln 2)^2$. At low counts the delta method breaks down (it assumes the
# transform is nearly straight over the spread of the data), and the variance
# depends strongly on $c$: a small $c$ spreads zeros far below the ones. The
# choice of $c$ is a modelling decision, which is one reason count models
# (Topic 20) are preferred for testing.
#
# ## 4. Beta values and M-values
#
# A methylation beta value $\beta$ (fraction methylated) is bounded in $(0, 1)$;
# its variance shrinks near 0 and 1. The M-value spreads the ends (eq. (2.4)):
#
# $$M = \log_2\!\left(\frac{\beta}{1-\beta}\right)$$
#
# where $\beta/(1-\beta)$ is the odds of a methylated copy.
#
# **What this cell does.** Simulates 3,000 [CpGs](../../../glossary.md#cpg) with the same noise on the M
# scale, and plots the SD across 6 samples against the mean on each scale.
# **Output:** a figure.

# %%
mM = rng.uniform(-6, 6, 3000)
M = mM[:, None] + rng.normal(0, 0.6, (3000, 6))
B = 2 ** M / (1 + 2 ** M)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].scatter(B.mean(1), B.std(1, ddof=1), s=3, color=COLORS["red"], alpha=0.4)
ax[0].set_xlabel("mean beta"); ax[0].set_ylabel("SD across samples"); ax[0].set_title("beta: spread depends on the mean")
ax[1].scatter(M.mean(1), M.std(1, ddof=1), s=3, color=COLORS["blue"], alpha=0.4)
ax[1].set_xlabel("mean M"); ax[1].set_title("M: roughly constant spread")
show(fig, "beta_vs_m")

# %% [markdown]
# **What you see.** On the beta scale the SD is a hump; on the M scale it is
# flat. Linear models assume a constant variance, so **model on M, report on
# beta** (Topic 23).
#
# ## 5. arcsinh for cytometry
#
# Cytometry intensities can be negative after compensation, so $\log$ fails.
# The arcsinh is linear near 0 and logarithmic far out (eq. (2.5)):
#
# $$y \mapsto \operatorname{arcsinh}\!\left(\frac{y}{c}\right) = \ln\!\left(\frac{y}{c} + \sqrt{\frac{y^2}{c^2} + 1}\right)$$
#
# where $c$ is the cofactor (5 for mass cytometry, 150 for flow).
#
# **What this cell does.** Simulates a negative and a positive population of
# cells and plots the raw values and their arcsinh with cofactor 5 and 150.

# %%
x = np.r_[rng.normal(0, 20, 3000), rng.lognormal(np.log(800), 0.5, 3000)]
fig, ax = plt.subplots(1, 3, figsize=(12, 3.2))
ax[0].hist(x, bins=80, color=COLORS["grey"]); ax[0].set_title("raw intensity")
for a, c, col in [(ax[1], 5, "purple"), (ax[2], 150, "orange")]:
    a.hist(np.arcsinh(x / c), bins=80, color=COLORS[col]); a.set_title(f"arcsinh(x / {c})")
show(fig, "arcsinh")

# %% [markdown]
# **What you see.** Raw: the negative population is squashed against 0. After
# arcsinh the two populations separate; the cofactor sets how much of the
# low-intensity noise is stretched out, which changes the gates you would draw.
#
# ## 6. Compositional closure
#
# If only relative abundances are observed, each sample's shares add to 1 (eqs.
# (2.6)-(2.7)):
#
# $$\sum_{d=1}^{D} x_d = 1, \qquad \sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \ \text{ for every } c$$
#
# where $x_d$ is the share of part $d$ (a taxon, a cell type) and $D$ the number
# of parts. Since $\operatorname{Cov}(x_c, x_c)$ is a positive variance, the
# other [covariances](../../../glossary.md#covariance) of part $c$ must sum to a negative number: negative
# [correlations](../../../glossary.md#correlation) are manufactured by arithmetic.
#
# **What this cell does.** Simulates 5 cell types with *independent* absolute
# counts, converts them to shares, and compares the correlation matrices.
# **Output:** a two-panel heatmap.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `A / A.sum(axis=1, keepdims=True)` | `A / rowSums(A)` | divide each row by its total |
# | `np.corrcoef(A.T)` | `cor(A)` | correlations between columns |

# %%
A = rng.lognormal(np.log([100, 80, 60, 40, 20]), 0.5, (500, 5))
P = A / A.sum(axis=1, keepdims=True)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
for a, mat, title in [(ax[0], A, "absolute counts"), (ax[1], P, "shares (closed)")]:
    r = np.corrcoef(mat.T); im = a.imshow(r, vmin=-1, vmax=1, cmap="coolwarm")
    for i in range(5):
        for j in range(5):
            a.text(j, i, f"{r[i, j]:.2f}", ha="center", va="center", fontsize=8)
    a.set_title(title); a.grid(False)
show(fig, "closure")
print("covariances of type 1 with every type (sum):", np.cov(P.T)[0].sum().round(6))

# %% [markdown]
# **What you see.** Independent counts give correlations near 0; the same data
# as shares show negative correlations everywhere, and the covariances of each
# part sum to 0 exactly. Correlation networks on relative abundances are
# therefore misleading (Topics 10 and 26).
#
# # Problems
#
# ## Problem 1: Match by name, not by position
#
# The sample table below arrived sorted by batch:
#
# **What this cell does.** Sorts the sample table by batch **without**
# reordering the assay columns: the silent mistake this section is about.
# **Output:** the re-sorted table; compare its sample order with the assay's
# column order.

# %%
C_bad = C.sort_values("batch")
show_table(C_bad)

# %% [markdown]
# **Your task.** Re-order `C_bad` to match the columns of `Y` and verify the
# contract.
#
# **Hint.** Select rows by the names in `Y.columns`.
#
# **What you should see.** `True` / `TRUE`, and S2 labelled ctrl again.

# %%
with exercise():
    C_fixed = C_bad.loc[___]
    print("contract holds:", Y.columns.equals(C_fixed.index), "; S2 is", C_fixed.loc["S2", "condition"])
## SOLUTION (uncomment to check)
# C_fixed = C_bad.loc[Y.columns]
# print("contract holds:", Y.columns.equals(C_fixed.index), "; S2 is", C_fixed.loc["S2", "condition"])

# %% [markdown]
# **Explanation.** Indexing by names cannot be scrambled by sorting; indexing by
# position can.
#
# ## Problem 2: What the pseudocount does to zeros
#
# **Your task.** For counts 0, 1, 2, 10, 100 compute $\log_2(y + c)$ for
# $c = 1$ and $c = 0.01$, and the gap between the transformed 0 and 1.
#
# **What you should see.** With $c = 1$ the gap is 1; with $c = 0.01$ it is
# about 6.7: a single read looks like a 100-fold change.

# %%
with exercise():
    y_ = np.array([0, 1, 2, 10, 100])
    tab = pd.DataFrame({"count": y_, "c = 1": np.log2(y_ + 1), "c = 0.01": np.log2(y_ + ___)})
    show_table(tab)
    print("gap between 0 and 1:", tab["c = 1"][1] - tab["c = 1"][0], "vs", round(tab["c = 0.01"][1] - tab["c = 0.01"][___], 2))
## SOLUTION (uncomment to check)
# y_ = np.array([0, 1, 2, 10, 100])
# tab = pd.DataFrame({"count": y_, "c = 1": np.log2(y_ + 1), "c = 0.01": np.log2(y_ + 0.01)})
# show_table(tab)
# print("gap between 0 and 1:", tab["c = 1"][1] - tab["c = 1"][0], "vs", round(tab["c = 0.01"][1] - tab["c = 0.01"][0], 2))

# %% [markdown]
# **Explanation.** With a tiny pseudocount, zeros become extreme [outliers](../../../glossary.md#outlier) on the
# log scale and dominate distances and [PCA](../../../glossary.md#principal-component-analysis) (Topic 17). Report $c$ and check that
# conclusions survive changing it.
#
# ## What to take away
#
# 1. Keep assay, sample and feature tables aligned **by name** (eq. (2.1)).
# 2. The support of a measurement suggests its model.
# 3. $\log_2(y + c)$: low counts stay noisy and $c$ matters (eq. (2.3)).
# 4. Model methylation on M, report on beta; use arcsinh for cytometry.
# 5. Shares that sum to 1 manufacture negative correlations (eq. (2.7)).
#
# **Next:** [Module 03](03_exploratory_data_analysis.ipynb).
