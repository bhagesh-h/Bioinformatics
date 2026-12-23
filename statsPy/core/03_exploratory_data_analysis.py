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
# # Module 03: Exploratory data analysis and QC
#
# **Curriculum link:** Topic 3, equations (3.1)-(3.11)
# ([Topic 3](../../../docs/topics/topic-3-exploratory-data-analysis.md))
# **Assumes:** `02`, `F3`.
# **Reading order:** step 11 of 74, about 135 minutes.
#
# **Next:** [Module 04 Probability models and sampling](04_probability_and_sampling.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 02 laid the data out and put them on a sensible scale. Before any
# test, the next step is always to *look*: at the shape of each variable, at
# [outliers](../../../docs/terms/outlier.md) and failed samples, at how the spread changes with the level, and
# at the large patterns across samples. What we see here decides the
# probability model of Module 04 and every analysis after it.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the empirical CDF and how far it can be from the truth, eqs. (3.1)-(3.2) | an ECDF plot with a confidence band |
# | showing a whole distribution: kernel density, violin, raincloud, ridgeline | a `describe` library file and three plot functions |
# | robust spread: the MAD and the single-cell QC rule, eqs. (3.3)-(3.5) | outlier flags as True/False arrays |
# | the mean-variance plot as the assay's fingerprint, eq. (3.6) | per-row means and [variances](../../../docs/terms/variance.md); NB count simulation |
# | why "test for normality first" fails, eq. (3.7) | `stats.shapiro` |
# | the standard QC plots: [library size](../../../docs/terms/library-size.md), [correlation](../../../docs/terms/correlation.md) heatmap, [PCA](../../../docs/terms/principal-component-analysis.md) by batch | log-CPM and principal components with `np.linalg.svd` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
from scipy import stats             # scipy.stats: distributions and tests
import course                       # course helpers: course.show(), course.check()
from biostat import distributions, estimation, plots, transforms   # course library

course.setup("03_exploratory_data_analysis")
rng = np.random.default_rng(13)

# %% [markdown]
# ## 1. The empirical CDF, and how much a small sample can tell you
#
# The most complete summary of a sample is the sample itself, sorted. The
# **empirical CDF** (ECDF) draws exactly that: for each value $t$, the
# fraction of observations at or below it. It needs no bins and no choices.
# How far can it be from the true CDF? The DKW inequality gives a bound (with
# the best possible constant, Massart 1990) (eqs. (3.1)-(3.2)):
#
# $$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \qquad \Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}$$
#
# where $\mathbb{1}\{y_i \le t\}$ is 1 if observation $i$ is at most $t$ and 0
# otherwise, $F$ the true CDF, $\sup_t$ the largest gap over all $t$, and
# $\epsilon$ a tolerance. Setting the right side to 0.05 gives a 95% band of
# half-width $\epsilon = \sqrt{\ln(2/0.05)/(2n)}$.
#
# A new library file, `describe.py`, collects the tools for describing data;
# the ECDF is its first entry. The plot function draws the ECDF as steps
# (`ax.step(..., where="post")`) with its band.

# %%
# Saved in the course library as biostat/describe.py
def ecdf(values):
    """Sorted values and the fraction of observations at or below each (eq. (3.1))."""
    sorted_values = np.sort(np.asarray(values, dtype=float))
    fractions = np.arange(1, len(sorted_values) + 1) / len(sorted_values)
    return sorted_values, fractions

def dkw_half_width(n, level=0.95):
    """Half-width of the DKW confidence band around an ECDF (eq. (3.2))."""
    return np.sqrt(np.log(2 / (1 - level)) / (2 * n))

# %%
# Saved in the course library as biostat/plots.py
def ecdf_plot(ax, values, color="#2166ac", band=True, label="ECDF"):
    """Step plot of the ECDF, with its 95% DKW band if `band` is True."""
    from biostat import describe
    sorted_values, fractions = describe.ecdf(values)
    ax.step(sorted_values, fractions, where="post", color=color, label=label)
    if band:
        half = describe.dkw_half_width(len(sorted_values))
        ax.fill_between(sorted_values, np.clip(fractions - half, 0, 1),
                        np.clip(fractions + half, 0, 1), step="post", color=color, alpha=0.2,
                        label=f"95% band (+/- {half:.2f})")
    ax.set_ylabel("fraction <= value")
    return ax

# %% [markdown]
# `ecdf_plot` loads `describe` inside the function (`from biostat import
# describe`), because in this notebook `describe` is being written right now;
# in the library the two files simply import each other's tools.
#
# Two samples from a standard normal, of size 6 and 200, against the true
# CDF:

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
t_grid = np.linspace(-3.5, 3.5, 200)
for ax, n in zip(axes, [6, 200]):
    ecdf_plot(ax, distributions.Normal(0, 1).sample(n, rng))
    ax.plot(t_grid, stats.norm.cdf(t_grid), color=plots.PALETTE["red"], label="true CDF")
    ax.set_title(f"n = {n}")
    ax.set_xlabel("y")
    ax.legend(fontsize=8, loc="lower right")
    print(f"n = {n}: band half-width {dkw_half_width(n):.3f}")
course.show(fig, "ecdf_dkw")

# %% [markdown]
# **What you see.** With 6 values the band is $\pm 0.55$: almost any
# distribution is compatible, so "the data look non-normal" means little in
# small samples. With 200 values the band is $\pm 0.10$.

# %% [markdown]
# ## 2. Showing a whole distribution: density, violin, raincloud, ridgeline
#
# ECDFs are exact but hard to read at a glance. In 703 papers from top
# physiology journals, most figures showed continuous data as bar or line
# graphs (Weissgerber et al. 2015). A bar with an error bar hides almost
# everything: the number of points, the shape, a second peak. Modern figures
# show the shape itself. Most of those pictures rest on one tool, the **kernel
# density estimate** (KDE): a smooth version of a [histogram](../../../docs/terms/histogram.md). Put a small bell
# curve (the kernel $K$, here a standard normal) on every data point and add
# them up (eq. (3.8)):
#
# $$\hat f(t) = \frac{1}{n h}\sum_{i=1}^{n} K\!\left(\frac{t - y_i}{h}\right), \qquad h = 0.9\,\min\!\left(s, \frac{\mathrm{IQR}}{1.34}\right) n^{-1/5}$$
#
# where $\hat f(t)$ is the estimated density at $t$, $y_i$ the $n$ data
# points, $h$ the **bandwidth** (the width of each little bell), $s$ the sample
# SD and IQR the [interquartile range](../../../docs/terms/range-and-interquartile-range.md)
# (the spread of the middle half of the data). The second formula is
# Silverman's rule of thumb for $h$: too small and the curve is spiky, too
# large and real peaks are smoothed away.

# %%
# Saved in the course library as biostat/describe.py
def silverman_bandwidth(values):
    """Silverman's rule of thumb for the KDE bandwidth h."""
    values = np.asarray(values, dtype=float)
    q75, q25 = np.percentile(values, [75, 25])
    spread = min(np.std(values, ddof=1), (q75 - q25) / 1.34)
    return 0.9 * spread * len(values) ** (-1 / 5)

def kernel_density(values, grid, bandwidth=None):
    """Kernel density estimate at the points of `grid`, with a normal kernel."""
    values = np.asarray(values, dtype=float)
    grid = np.asarray(grid, dtype=float)
    h = bandwidth or silverman_bandwidth(values)
    distances = (grid[:, None] - values[None, :]) / h
    kernel = np.exp(-distances ** 2 / 2) / np.sqrt(2 * np.pi)
    return np.sum(kernel, axis=1) / (len(values) * h)

# %% [markdown]
# `grid[:, None] - values[None, :]` makes a table of every grid point minus
# every data point (one row per grid point), so the whole sum is computed at
# once.
#
# Our test data: an expression marker in four groups of 60 cells. Group B
# contains two kinds of cells (responders and non-responders), so it has two
# peaks, yet the same mean as the control. Group C is skewed. The first
# picture shows the KDE of group B with three bandwidths, over its
# histogram.

# %%
marker_groups = {
    "control": distributions.Normal(10, 1.2).sample(60, rng),
    "drug A": distributions.Normal(11.5, 1.2).sample(60, rng),
    "drug B": np.concatenate([distributions.Normal(8, 0.7).sample(30, rng),
                              distributions.Normal(12, 0.7).sample(30, rng)]),
    "drug C": 8 + distributions.LogNormal(1.8, 0.6).sample(60, rng),
}

group_b = marker_groups["drug B"]
grid = np.linspace(4, 16, 300)
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.hist(group_b, bins=20, density=True, color=plots.PALETTE["light"], label="histogram")
h_rule = silverman_bandwidth(group_b)
for h, colour, name in [(0.15, "orange", "h = 0.15 (too small)"),
                        (h_rule, "blue", f"h = {h_rule:.2f} (Silverman)"),
                        (2.0, "red", "h = 2.0 (too large)")]:
    ax.plot(grid, kernel_density(group_b, grid, h), color=plots.PALETTE[colour], linewidth=2, label=name)
ax.set_xlabel("marker")
ax.set_ylabel("density")
ax.set_title("Kernel density of drug B: the bandwidth decides what you see")
ax.legend(fontsize=8)
course.show(fig, "kde_bandwidth")

# %% [markdown]
# **What you see.** A tiny bandwidth turns noise into peaks; a huge one
# merges the two real groups into one hump. Silverman's rule keeps both
# peaks. Always show the bandwidth, or at least the points.
#
# Now three plot functions built on the KDE, all for the library:
#
# - a **violin** is the KDE drawn sideways and mirrored, so groups sit side
#   by side;
# - a **raincloud** (Allen et al. 2019) is half a violin (the cloud), a box
#   plot, and the raw points (the rain), so it shows shape, summary and data
#   together;
# - a **ridgeline** stacks the densities of many groups above each other,
#   slightly overlapping; it suits many groups, such as cell types or time
#   points.

# %%
# Saved in the course library as biostat/plots.py
GROUP_COLOURS = ["#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83", "#636363",
                 "#1b9e77", "#e7298a"]

def violin(ax, groups, colors=None, width=0.4, title="", ylabel="value"):
    """Mirrored kernel density of each group, side by side, with the median.

    groups  a dictionary {group name: array of values}
    """
    from biostat import describe
    colors = colors or GROUP_COLOURS
    for i, (name, values) in enumerate(groups.items()):
        grid = np.linspace(np.min(values), np.max(values), 200)
        density = describe.kernel_density(values, grid)
        half = width * density / np.max(density)
        ax.fill_betweenx(grid, i - half, i + half, color=colors[i % len(colors)], alpha=0.6)
        ax.plot([i - 0.15, i + 0.15], [np.median(values)] * 2, color="black", linewidth=2)
    ax.set_xticks(range(len(groups)), list(groups))
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    return ax

def raincloud(ax, groups, colors=None, rng=None, title="", ylabel="value"):
    """Raincloud plot: half violin (cloud), box plot and jittered points (rain)."""
    from biostat import describe
    colors = colors or GROUP_COLOURS
    rng = rng or np.random.default_rng(0)
    for i, (name, values) in enumerate(groups.items()):
        colour = colors[i % len(colors)]
        grid = np.linspace(np.min(values), np.max(values), 200)
        density = describe.kernel_density(values, grid)
        ax.fill_betweenx(grid, i, i + 0.4 * density / np.max(density), color=colour, alpha=0.6)
        ax.boxplot(values, positions=[i - 0.08], widths=0.08, showfliers=False,
                   medianprops={"color": "black"}, patch_artist=True,
                   boxprops={"facecolor": "white"})
        ax.scatter(i - 0.25 + rng.uniform(-0.06, 0.06, len(values)), values, s=6,
                   color=colour, alpha=0.6)
    ax.set_xticks(range(len(groups)), list(groups))
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    return ax

def ridgeline(ax, groups, colors=None, overlap=1.6, title="", xlabel="value"):
    """Densities of many groups stacked above each other (a ridgeline plot)."""
    from biostat import describe
    colors = colors or GROUP_COLOURS
    all_values = np.concatenate([np.asarray(v, dtype=float) for v in groups.values()])
    grid = np.linspace(np.min(all_values), np.max(all_values), 300)
    names = list(groups)
    for row, name in enumerate(reversed(names)):
        density = describe.kernel_density(groups[name], grid)
        scaled = overlap * density / np.max(density)
        colour = colors[(len(names) - 1 - row) % len(colors)]
        ax.fill_between(grid, row, row + scaled, color=colour, alpha=0.7, zorder=len(names) - row)
        ax.plot(grid, row + scaled, color="black", linewidth=0.6, zorder=len(names) - row)
    ax.set_yticks(range(len(names)), list(reversed(names)))
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.grid(False)
    return ax

# %% [markdown]
# The same four groups drawn five ways. The first panel is the bar chart of
# means with SE bars, for comparison; the others use the library.

# %%
from biostat import describe       # the file this notebook is writing, now loaded

fig, axes = plt.subplots(1, 5, figsize=(17, 3.6))
means = [np.mean(v) for v in marker_groups.values()]
errors = [estimation.describe_sample(v)["se"] for v in marker_groups.values()]
axes[0].bar(list(marker_groups), means, yerr=errors, capsize=4, color=plots.GROUP_COLOURS[:4], alpha=0.7)
axes[0].set_title("bar = mean, +/- SE")
axes[1].boxplot(list(marker_groups.values()), tick_labels=list(marker_groups))
axes[1].set_title("box plot")
violin(axes[2], marker_groups, title="violin")
raincloud(axes[3], marker_groups, title="raincloud")
ridgeline(axes[4], marker_groups, title="ridgeline", xlabel="marker")
for ax in axes[:4]:
    ax.tick_params(axis="x", labelrotation=30)
course.show(fig, "distribution_plots")

# %% [markdown]
# **What you see.** The bar chart says control and drug B are the same. Every
# other panel shows that drug B splits the cells into two groups, one lower and
# one higher than control, which is a different biological story. The box
# plot shows that drug B is wider but not *why*; the violin, raincloud and
# ridgeline show the two peaks, and the raincloud also shows every point and
# how many there are. Use bars for counts, not for distributions.

# %% [markdown]
# ## 3. Robust spread and the single-cell QC rule
#
# Looking at distributions also means finding the values that do not belong:
# damaged cells, failed libraries, typing errors. A threshold of "mean $\pm$ 3
# SD" sounds natural, but the outliers themselves move the mean and inflate
# the SD. The **median absolute deviation** (MAD) avoids that, and it is a
# common rule in single-cell QC (Lun et al. 2016 remove cells more than 3 MADs
# below the median) (eqs. (3.3)-(3.5)):
#
# $$\mathrm{MAD} = \operatorname{median}_i |y_i - \operatorname{median}(y)|, \qquad \hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}, \qquad \text{flag } i \text{ if } |y_i - \operatorname{median}(y)| > k\,\hat\sigma_{\mathrm{MAD}}$$
#
# where 1.4826 makes $\hat\sigma_{\mathrm{MAD}}$ equal to the SD for normal
# data (the MAD of a [standard normal](../../../docs/terms/standard-normal-and-z-score.md)
# is 0.6745 = 1/1.4826), and $k$ is 3 or 5. The MAD tolerates up to 50% bad
# values; the SD tolerates none.

# %%
# Saved in the course library as biostat/describe.py
def mad_sigma(values):
    """Robust SD: 1.4826 x the median absolute deviation (eqs. (3.3)-(3.4))."""
    values = np.asarray(values, dtype=float)
    return 1.4826 * np.median(np.abs(values - np.median(values)))

def mad_outliers(values, k=3.0):
    """True for values more than k robust SDs from the median (eq. (3.5))."""
    values = np.asarray(values, dtype=float)
    return np.abs(values - np.median(values)) > k * mad_sigma(values)

# %% [markdown]
# The data: log total counts of 2,000 cells, of which 100 are damaged (far
# fewer counts). We know which are damaged because we made them, so we can
# score both rules.

# %%
good_cells = distributions.Normal(9, 0.4).sample(1900, rng)
damaged_cells = distributions.Normal(6.5, 0.6).sample(100, rng)
log_counts = np.concatenate([good_cells, damaged_cells])
is_damaged = np.concatenate([np.zeros(1900, dtype=bool), np.ones(100, dtype=bool)])

flag_sd = np.abs(log_counts - np.mean(log_counts)) > 3 * np.std(log_counts, ddof=1)
flag_mad = mad_outliers(log_counts, k=3)
course.show_table(pd.DataFrame({
    "rule": ["mean +/- 3 SD", "median +/- 3 MAD"],
    "damaged cells caught (of 100)": [np.sum(flag_sd & is_damaged), np.sum(flag_mad & is_damaged)],
    "good cells wrongly flagged": [np.sum(flag_sd & ~is_damaged), np.sum(flag_mad & ~is_damaged)],
}))

fig, ax = plt.subplots()
plots.hist_with_lines(ax, log_counts, bins=80, color=plots.PALETTE["grey"],
                      lines={"mean - 3 SD": np.mean(log_counts) - 3 * np.std(log_counts, ddof=1),
                             "median - 3 MAD": np.median(log_counts) - 3 * mad_sigma(log_counts)},
                      title="The damaged cells inflate the SD and hide themselves",
                      xlabel="log total counts per cell", ylabel="cells")
course.show(fig, "mad_qc")

# %% [markdown]
# **What you see.** The damaged cells pull the mean down and inflate the SD,
# so the SD threshold sits too low and misses many of them. The MAD threshold
# stays anchored to the good cells and catches almost all.

# %% [markdown]
# ### Example 1: Build the MAD rule yourself
#
# **Goal.** Using `log_counts` from Section 3, compute the MAD by its
# definition (eq. (3.3)), rescale it (eq. (3.4)) and count the cells flagged
# with $k = 5$. Compare with the library function `mad_sigma`.

# %%
centre = np.median(log_counts)
mad = np.median(np.abs(log_counts - centre))
sigma_hat = 1.4826 * mad
n_flagged = np.sum(np.abs(log_counts - centre) > 5 * sigma_hat)
print(f"MAD = {mad:.3f}, sigma_hat = {sigma_hat:.3f} (library: {mad_sigma(log_counts):.3f}), "
      f"flagged with k = 5: {n_flagged}")

# %% [markdown]
# **What you see.** $\hat\sigma_{\mathrm{MAD}} \approx 0.4$ (the SD of
# the good cells), the same as `mad_sigma`, and roughly 90 cells flagged.
#
# **Why.** The median and MAD ignore the damaged tail, so the
# threshold reflects the good cells. $k = 5$ is more lenient than 3; report
# which you used.

# %% [markdown]
# ## 4. The mean-variance plot is the assay's fingerprint
#
# One picture tells you which probability model an assay needs: for each
# feature $g$, plot its sample variance $s_g^2$ against its mean
# $\bar y_g$ (eq. (3.6)):
#
# $$s_g^2 \approx \bar{y}_g \Rightarrow \text{Poisson}; \qquad s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \Rightarrow \text{negative binomial}; \qquad s_g^2 \approx \text{const} \Rightarrow \text{normal}$$
#
# where $\phi$ is the
# [NB](../../../docs/terms/negative-binomial-distribution.md)
# [dispersion](../../../docs/terms/dispersion.md) (F3).
#
# To try it we need a whole matrix of counts, genes x samples, each gene with
# its own mean. RNA-seq modules will need this again and again, so the
# simulator goes into the library. It is the two-step NB recipe of F3 (a
# gamma rate, then a [Poisson](../../../docs/terms/poisson-distribution.md) count) applied to a matrix of means at once.

# %%
# Saved in the course library as biostat/simulate.py
def negative_binomial_counts(means, dispersion, rng):
    """NB counts with the given means (any shape) and dispersion phi.

    Each count gets its own gamma-distributed rate (mean = means,
    variance = phi * means^2), then a Poisson draw at that rate, so
    Var = mean + phi * mean^2. `dispersion` may be one number or one value
    per row of `means` (one per gene).
    """
    means = np.asarray(means, dtype=float)
    dispersion = np.asarray(dispersion, dtype=float)
    if dispersion.ndim == 1 and means.ndim == 2:
        dispersion = dispersion[:, None]                 # one value per row (gene)
    dispersion = np.broadcast_to(dispersion, means.shape)
    rate = rng.gamma(shape=1 / dispersion, scale=means * dispersion)
    return rng.poisson(rate)

# %% [markdown]
# The plot function takes the per-feature means and variances and, if given
# a dispersion, adds the Poisson and NB curves.

# %%
# Saved in the course library as biostat/plots.py
def mean_variance_plot(ax, means, variances, dispersion=None, color="#636363", title=""):
    """Per-feature variance against mean on log-log axes, with the Poisson
    line (variance = mean) and the NB curve (mean + phi mean^2) if phi is given."""
    means = np.asarray(means, dtype=float)
    variances = np.asarray(variances, dtype=float)
    keep = (means > 0) & (variances > 0)
    ax.scatter(means[keep], variances[keep], s=3, color=color, alpha=0.5)
    if dispersion is not None:
        grid = np.logspace(np.log10(np.min(means[keep])), np.log10(np.max(means[keep])), 50)
        ax.plot(grid, grid, color="#2166ac", label="Poisson: var = mean")
        ax.plot(grid, grid + dispersion * grid ** 2, color="#b2182b",
                label=f"NB: var = mean + {dispersion} mean^2")
        ax.legend(fontsize=8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("feature mean")
    ax.set_ylabel("feature variance")
    ax.set_title(title)
    return ax

# %%
gene_means = np.exp(rng.uniform(np.log(0.5), np.log(3000), 2000))
counts = negative_binomial_counts(np.repeat(gene_means[:, None], 6, axis=1), 0.15, rng)
intensities = rng.normal(rng.uniform(8, 16, 2000)[:, None], 0.3, (2000, 6))

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
mean_variance_plot(axes[0], np.mean(counts, axis=1), np.var(counts, axis=1, ddof=1),
                   dispersion=0.15, title="RNA-seq counts: NB")
axes[1].scatter(np.mean(intensities, axis=1), np.var(intensities, axis=1, ddof=1), s=3,
                color=plots.PALETTE["green"], alpha=0.5)
axes[1].set_yscale("log")
axes[1].set_xlabel("feature mean")
axes[1].set_title("log intensities: constant variance")
course.show(fig, "mean_variance")

# %% [markdown]
# **What you see.** Counts follow the NB curve (the variance grows like the
# mean squared); log intensities scatter around a constant variance. This plot
# tells you which [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) to use; edgeR and DESeq2 are built on this curve
# (Robinson et al. 2010; Love et al. 2014; Topic 20).

# %% [markdown]
# ### Example 2: Read the dispersion off the mean-variance plot
#
# **Goal.** From the simulated `counts` of Section 4, estimate $\phi$ for
# genes with mean above 100 by the moment formula
# $\hat\phi = (s^2 - \bar y)/\bar y^2$, and take the median.

# %%
gene_mean = np.mean(counts, axis=1)
gene_variance = np.var(counts, axis=1, ddof=1)
high = gene_mean > 100
phi_hat = np.median((gene_variance[high] - gene_mean[high]) / gene_mean[high] ** 2)
print(f"median moment estimate of phi: {phi_hat:.3f} (truth 0.15)")

# %% [markdown]
# **What you see.** About 0.15, the value used to simulate.
#
# **Why.** With 6 samples each gene's estimate is noisy (the median
# is slightly below the truth because the distribution of $s^2$ is skewed),
# which is why DESeq2 and edgeR borrow strength across genes (Topic 20).

# %% [markdown]
# ## 5. Why "test for normality first, then choose the test" fails
#
# A common habit is to run a normality test and pick the analysis from its
# verdict. Section 1 already hinted at the problem: small samples say little
# about shape. The usual shape summaries are the sample
# [skewness](../../../docs/terms/skewness.md) and excess kurtosis (eq. (3.7)):
#
# $$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3, \qquad m_k = \frac{1}{n}\sum_i (y_i - \bar y)^k$$
#
# where $m_k$ is the $k$-th central moment; under normality
# $\operatorname{Var}(g_1) \approx 6/n$, so with small $n$ the skewness itself
# is very noisy. We run the Shapiro-Wilk test (`stats.shapiro`) 2,000 times
# on clearly skewed [log-normal](../../../docs/terms/log-normal-distribution.md) samples of several sizes.

# %%
rows = []
for n in [5, 10, 20, 50, 200]:
    skewed_samples = [distributions.LogNormal(1, 0.5).sample(n, rng) for _ in range(2000)]
    rejected = np.mean([stats.shapiro(sample).pvalue < 0.05 for sample in skewed_samples])
    rows.append({"n": n, "SE of skewness sqrt(6/n)": np.sqrt(6 / n),
                 "Shapiro rejects (skewed data)": rejected})
pretest = pd.DataFrame(rows)
course.show_table(pretest)

fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.plot(pretest["n"], pretest["Shapiro rejects (skewed data)"], "o-", color=plots.PALETTE["purple"])
ax.set_xscale("log")
ax.set_xlabel("sample size n")
ax.set_ylabel("power to detect skew")
ax.set_title("The normality test is blind exactly when n is small")
course.show(fig, "normality_pretest")

# %% [markdown]
# **What you see.** With 5 or 10 values the test rarely notices clear skew,
# which is when the [t-test](../../../docs/terms/t-test.md) would be most affected; with 200 it flags skew so
# mild that the t-test does not care. Choose the method from knowledge of the
# measurement (Section 4), not from a pretest.
#
# Rochon et al. (2012) studied the habit itself. With exponential data and
# $n = 30$, a t-test run only after a passed normality test was wrong 11% to
# 17% of the time instead of 5%; the t-test without the pretest was wrong 4.7%
# of the time. Averaged over both branches (t-test or rank test), the two-step
# routine stayed close to 5%. So the pretest gains nothing here, and it
# distorts the test you end up reporting.

# %% [markdown]
# ## 6. The standard QC battery
#
# The last look is at the samples as a whole. Before any test of a genomics
# experiment, three plots catch most disasters: the **library size** of each
# sample (total reads), the **sample-sample correlation** heatmap, and a
# **PCA** of the samples, coloured by every variable in the sample table.
#
# Two more library helpers make them. `log_cpm` turns counts into log counts
# per million (each sample scaled to the same total, then $\log_2$ with a
# pseudocount; Topic 20 explains why). `principal_components` finds the
# directions along which samples differ most, with the [singular value](../../../docs/terms/eigenvalue-and-singular-value.md)
# decomposition (`np.linalg.svd`); Topic 17 explains PCA properly, and for now
# it is enough that PC1 is the biggest pattern across samples.

# %%
# Saved in the course library as biostat/transforms.py
def log_cpm(counts, pseudocount=1.0):
    """log2 counts per million: each sample (column) scaled to 1e6 total reads."""
    counts = np.asarray(counts, dtype=float)
    return np.log2(counts / np.sum(counts, axis=0) * 1e6 + pseudocount)

# %%
# Saved in the course library as biostat/describe.py
def principal_components(matrix, n_components=2):
    """PCA of the COLUMNS of a features x samples matrix.

    Centres each feature (row), then uses the singular value decomposition.
    Returns (scores, share_of_variance): scores has one row per sample and
    n_components columns; share_of_variance is the fraction of the total
    variance each component explains.
    """
    matrix = np.asarray(matrix, dtype=float)
    centred = matrix - np.mean(matrix, axis=1, keepdims=True)
    _, singular_values, right_vectors = np.linalg.svd(centred, full_matrices=False)
    scores = right_vectors[:n_components].T * singular_values[:n_components]
    share = singular_values ** 2 / np.sum(singular_values ** 2)
    return scores, share[:n_components]

# %% [markdown]
# A 12-sample RNA-seq experiment in two batches, simulated with the library's
# NB counter. One library failed (sample 4 got a tenth of the reads), and the
# batch shifts every gene by a random amount.

# %%
N_SAMPLES = 12
N_GENES = 1000
batch = np.repeat([0, 1], 6)
gene_baseline = np.exp(rng.normal(3, 1.5, N_GENES))
library_factor = rng.uniform(0.8, 1.2, N_SAMPLES) * 1e6 / np.sum(gene_baseline)
library_factor[4] *= 0.1                                             # sample 4: a failed library
batch_effect = rng.normal(0, 0.5, N_GENES)
expected = gene_baseline[:, None] * library_factor[None, :] * np.exp(np.outer(batch_effect, batch))
qc_counts = negative_binomial_counts(expected, 0.1, rng)

expression = log_cpm(qc_counts)
scores, share = principal_components(expression)
batch_colours = [plots.PALETTE["blue"] if b == 0 else plots.PALETTE["orange"] for b in batch]
sample_names = [f"S{i}" for i in range(N_SAMPLES)]

fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
axes[0].bar(range(N_SAMPLES), np.sum(qc_counts, axis=0) / 1e6, color=batch_colours)
axes[0].set_xticks(range(N_SAMPLES), sample_names, fontsize=7)
axes[0].set_ylabel("million reads")
axes[0].set_title("library size (S4 failed)")
plots.heatmap(axes[1], np.corrcoef(expression.T), sample_names, sample_names, cmap="viridis",
              colorbar_label="correlation", title="sample-sample correlation")
axes[2].scatter(scores[:, 0], scores[:, 1], c=batch_colours, s=40)
for i, name in enumerate(sample_names):
    axes[2].annotate(name, scores[i], fontsize=7, xytext=(3, 3), textcoords="offset points")
axes[2].set_xlabel(f"PC1 ({share[0]:.0%} of variance)")
axes[2].set_ylabel(f"PC2 ({share[1]:.0%})")
axes[2].set_title("PCA: blue = batch 1, orange = batch 2")
course.show(fig, "qc_battery")

# %% [markdown]
# **What you see.** The failed library stands out in the bar chart and as a
# darker row and column in the heatmap; in the PCA it sits apart, and the two
# batches separate along a main axis, telling you batch is a large source of
# variation (Topic 19). Run these plots before any test.
#
# [Module 04](04_probability_and_sampling.ipynb) takes what we saw here, such
# as counts that vary more than a Poisson allows, and builds probability
# models for it.
#

# %% [markdown]
# ## 7. Outlier and distribution tests in QC
#
# Methylation and expression papers often run formal tests during quality
# control: a test for one outlying value, a test that two distributions
# differ, and a screen for outlying samples. Each answers a narrow question,
# and each can mislead when its assumptions fail.
#
# **Grubbs' test** (Grubbs 1969) asks whether the most extreme value of a
# sample is too far from the rest for a [normal distribution](../../../docs/terms/normal-distribution.md) (eq. (3.9)):
#
# $$G = \frac{\max_i |x_i - \bar x|}{s}, \qquad G_{\text{crit}} = \frac{n - 1}{\sqrt n}\sqrt{\frac{t^2}{n - 2 + t^2}}, \quad t = t_{\alpha/(2n),\, n-2}$$
#
# where $\bar x$ and $s$ are the sample mean and SD, $n$ the sample size,
# and $t_{\alpha/(2n), n-2}$ the upper $\alpha/(2n)$ point of a t
# distribution with $n - 2$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). If $G > G_{\text{crit}}$ the
# value is called an outlier; papers often remove it and repeat. The catch:
# the test assumes the data are normal. On skewed data (Section 1) it flags
# perfectly real values.

# %%
def grubbs_test(values, alpha=0.05):
    """Grubbs' statistic G, its critical value (eq. (3.9)) and the index of the extreme value."""
    values = np.asarray(values, dtype=float)
    n = len(values)
    deviations = np.abs(values - values.mean())
    t = stats.t.ppf(1 - alpha / (2 * n), n - 2)
    critical = (n - 1) / np.sqrt(n) * np.sqrt(t ** 2 / (n - 2 + t ** 2))
    return deviations.max() / values.std(ddof=1), critical, int(np.argmax(deviations))


def flagged_by_repeated_grubbs(values, alpha=0.05):
    """Number of values removed by applying Grubbs' test repeatedly."""
    values = list(values)
    removed = 0
    while len(values) > 3:
        g, critical, worst = grubbs_test(values, alpha)
        if g <= critical:
            break
        values.pop(worst)
        removed += 1
    return removed


normal_flags = [flagged_by_repeated_grubbs(rng.normal(0, 1, 50)) for _ in range(1000)]
skewed_flags = [flagged_by_repeated_grubbs(rng.lognormal(0, 0.8, 50)) for _ in range(1000)]
print(f"repeated Grubbs on 50 clean values: normal data -> at least one 'outlier' in {np.mean(np.array(normal_flags) > 0):.1%} "
      f"of samples;  skewed data -> {np.mean(np.array(skewed_flags) > 0):.1%} (average {np.mean(skewed_flags):.1f} removed)")

# %% [markdown]
# **What you see.** On normal data Grubbs keeps its promise: it flags
# something in about 5% of clean samples. On skewed data with no outliers at
# all it flags values in most samples, about two from each. Check
# the shape first, consider a transform (log), and report what removing
# points does to the conclusions.
#
# The **Kolmogorov-Smirnov (KS) test** compares two whole distributions
# through their ECDFs (Section 1) (eq. (3.10)):
#
# $$D = \sup_x \big|\hat F_1(x) - \hat F_2(x)\big|$$
#
# where $\hat F_1$ and $\hat F_2$ are the two ECDFs and $\sup$ is the largest
# gap over all $x$. It reacts to any difference: centre, spread or shape.
# We compare the failed library S4 with a good sample S0, first on raw log2
# counts and then on log-CPM, which scales each sample to the same total:

# %%
raw = np.log2(qc_counts + 1)
for label, values in [("raw log2 counts", raw), ("log-CPM", expression)]:
    ks = stats.ks_2samp(values[:, 4], values[:, 0])
    print(f"KS, S4 vs S0 on {label:>15}: D = {ks.statistic:.3f}, p = {ks.pvalue:.2g}")

# %% [markdown]
# **What you see.** On raw counts the failed library's distribution is
# shifted far down (a tenth of the reads), and KS calls it very different. On
# log-CPM the two distributions nearly coincide: [normalisation](../../../docs/terms/normalisation.md) removed the
# library-size difference, which is what it is for. So a KS test on
# normalised data is a check that normalisation worked; a large $D$ there
# would point to a problem it cannot fix. With 1,000 genes read $D$, the
# size of the gap, more than the [p-value](../../../docs/terms/p-value.md), and remember that genes are not
# [independent observations](../../../docs/terms/independence-of-observations.md).
# 
# **A PCA screen for outlying samples.** Measure how far each sample lies
# from the centre of the PCA plot, in robust units per component (eq. (3.11)):
#
# $$z_i = \sqrt{\sum_{k=1}^{K}\left(\frac{u_{ik} - \operatorname{median}_j(u_{jk})}{\operatorname{MAD}_k}\right)^2}$$
#
# where $u_{ik}$ is sample $i$'s score on component $k$, $K$ the number of
# components used and $\text{MAD}_k$ the robust SD of component $k$ (eq.
# (3.4)). Samples with large $z_i$ are inspected, not removed blindly.

# %%
robust = np.array([(scores[:, k] - np.median(scores[:, k])) / mad_sigma(scores[:, k]) for k in range(2)]).T
distance = np.sqrt(np.sum(robust ** 2, axis=1))
course.show_table(pd.DataFrame({"sample": sample_names, "robust PCA distance": distance}).sort_values(
    "robust PCA distance", ascending=False).head(4), digits=2)

# %% [markdown]
# **What you see.** S4, the failed library, has by far the largest distance.
# The next samples are much closer to the centre. A sample that is far away
# because of biology (a different subtype) would also be flagged, which is
# why the screen points to samples to look at, not samples to drop.
#

# %% [markdown]
# ## What to take away
#
# 1. With small $n$ the ECDF band is wide: shape tells you little.
# 2. Show distributions, not bars: violins, rainclouds and ridgelines reveal
#    shapes a mean hides; state the bandwidth of any density.
# 3. Use the median and MAD for QC thresholds; the SD is dragged by the
#    outliers. Grubbs-type tests assume normality and flag real values in
#    skewed data; a robust PCA distance points to samples worth a look.
# 4. The mean-variance plot identifies the likelihood.
# 5. Do not pretest normality; choose methods from the measurement process.
# 6. Always plot library sizes, correlations and PCA by every
#    [covariate](../../../docs/terms/covariate.md).
#
# ## Sources
#
# - Allen M, et al. (2019). Raincloud plots: a multi-platform tool for robust data visualization. *Wellcome Open Research* 4:63. [doi](https://doi.org/10.12688/wellcomeopenres.15191.2)
# - Grubbs FE (1969). Procedures for detecting outlying observations in samples. *Technometrics* 11(1):1-21. [doi](https://doi.org/10.1080/00401706.1969.10490657)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - Lun ATL, McCarthy DJ, Marioni JC (2016). A step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor. *F1000Research* 5:2122. [doi](https://doi.org/10.12688/f1000research.9501.2)
# - Massart P (1990). The tight constant in the Dvoretzky-Kiefer-Wolfowitz inequality. *Annals of Probability* 18(3):1269-1283. [doi](https://doi.org/10.1214/aop/1176990746)
# - Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26(1):139-140. [doi](https://doi.org/10.1093/bioinformatics/btp616)
# - Rochon J, Gondan M, Kieser M (2012). To test or not to test: preliminary assessment of normality when comparing two independent samples. *BMC Medical Research Methodology* 12:81. [doi](https://doi.org/10.1186/1471-2288-12-81)
# - Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)
#
# **Next:** [Module 04](04_probability_and_sampling.ipynb).
