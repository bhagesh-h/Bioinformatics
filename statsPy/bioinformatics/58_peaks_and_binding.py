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
# # Module 58: Peaks: CUT&RUN, CUT&Tag and ChIP-seq
#
# **Curriculum link:** Topic 58, equations (58.1)-(58.8)
# ([Topic 58](../../../docs/topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md))
# **Assumes:** `04`, `08`, `20`, `23`, `36`.
# **Reading order:** step 52 of 74, about 120 minutes.
#
# **Next:** [Applied 24 GWAS association](24_gwas_association.ipynb).

# %% [markdown]
# ## Where we are
#
# ChIP-seq, CUT&RUN and CUT&Tag find where a protein or a histone mark sits
# on DNA. An antibody pulls down (ChIP) or cuts out (CUT&RUN, CUT&Tag) the
# DNA under the target, and the fragments are sequenced. After mapping, the
# data are **counts of fragments along the genome**. Every analysis then
# asks four questions, and each has its own statistics:
#
# - **Where is the signal?** A *peak* is a place with more fragments than the
#   background predicts. The background is a [Poisson](../../../docs/terms/poisson-distribution.md) model (Module 04),
#   but its rate changes along the genome, so the rate must be local (MACS).
# - **Is the experiment any good?** The fraction of reads in peaks ([FRiP](../../../docs/terms/frip-and-library-complexity.md)),
#   library complexity and duplicates (ENCODE guidelines).
# - **Do the replicates agree?** Rank agreement and the irreproducible
#   discovery rate ([IDR](../../../docs/terms/irreproducible-discovery-rate.md)), a cousin of the [false discovery rate](../../../docs/terms/false-discovery-rate.md) (Module 36).
# - **What changed between conditions?** Counts in regions, tested with the
#   count models of Module 20, after the right [normalisation](../../../docs/terms/normalisation.md) ([spike-in](../../../docs/terms/spike-in-normalisation.md) when
#   the whole mark changes) and with regions chosen without looking at the
#   groups (csaw, DiffBind).
#
# CUT&RUN and CUT&Tag have much less background than ChIP-seq. That changes
# which method works: a Poisson test against a near-zero rate calls almost
# anything, so CUT&RUN tools (SEACR) set the threshold from the IgG control.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the Poisson test of a bin against a local background, eqs. (58.1)-(58.2) | `scipy.stats.poisson.sf` |
# | calibrating a threshold with the control (sample swap, SEACR), eq. (58.3) | |
# | FRiP, the non-redundant fraction, and duplicates that arise by chance, eqs. (58.4)-(58.5) | |
# | replicate agreement: the top-k overlap and a simplified IDR, eq. (58.6) | an EM fit of a two-component mixture |
# | spike-in [calibration](../../../docs/terms/calibration.md) when the whole mark changes, eq. (58.7) | |
# | differential binding: choosing regions blind to the groups, and [Simes' method](../../../docs/terms/simes-method.md) for regions, eq. (58.8) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, testing       # course library

course.setup("58_peaks_and_binding")
rng = np.random.default_rng(58)

# %% [markdown]
# ## 1. A peak is more fragments than the local background predicts
#
# We cut a 10 Mb stretch of genome into 50,000 bins of 200 bp and count the
# fragments in each bin. Under the null, the count $X_b$ in bin $b$ is
# Poisson with rate $\lambda_b$, and the [p-value](../../../docs/terms/p-value.md) of an observed count $x_b$ is
# the chance of at least that many (eq. (58.1)):
#
# $$p_b = P(X_b \ge x_b \mid \lambda_b) = 1 - \sum_{k=0}^{x_b - 1} \frac{e^{-\lambda_b}\lambda_b^k}{k!}$$
#
# The question is which rate to use. The genome-wide rate
# $\lambda_{\text{BG}}$ (all ChIP reads divided by the number of bins) assumes
# the background is flat. It is not: open chromatin, copy-number gains and
# mapping biases give whole regions more reads, in the control as well as in
# the ChIP. MACS (Zhang et al. 2008) therefore estimates the rate around each
# bin from the **control** sample (input DNA or IgG) and keeps the largest of
# several estimates (eq. (58.2)):
#
# $$\lambda_{\text{local}} = \max\big(\lambda_{\text{BG}},\ \lambda_{1\text{k}},\ \lambda_{5\text{k}},\ \lambda_{10\text{k}}\big), \qquad \lambda_w = \frac{C_w}{w/200}\cdot\frac{N_{\text{ChIP}}}{N_{\text{control}}}$$
#
# where $C_w$ is the number of control fragments in the window of $w$ base
# pairs centred on the bin (so $C_w/(w/200)$ is the control count per
# 200 bp bin), and $N_{\text{ChIP}}/N_{\text{control}}$ rescales the control
# to the ChIP's sequencing depth. Taking the maximum is conservative: a bin
# counts as a peak only if it beats every one of these backgrounds.
#
# Our genome has a background that varies in 10 kb blocks, ten blocks with a
# fourfold copy-number gain, and 300 true binding sites.

# %%
n_bins, block = 50_000, 50                     # 200 bp bins; 50 bins = 10 kb
n_blocks = n_bins // block
bias = np.repeat(rng.lognormal(0, 0.4, n_blocks), block)
gained = rng.choice(n_blocks, 10, replace=False)
bias[np.isin(np.arange(n_bins) // block, gained)] *= 4
sites = rng.choice(n_bins, 300, replace=False)
enrichment = np.zeros(n_bins)
enrichment[sites] = rng.uniform(4, 25, 300)
chip = rng.poisson(2 * bias + enrichment)
control = rng.poisson(2 * bias)
is_site = enrichment > 0
print(f"ChIP fragments {chip.sum():,}, control fragments {control.sum():,}")

# %%
# Saved in the course library as biostat/peaks.py
import numpy as np
from scipy import stats


def window_rate(counts, width_bins):
    """Mean count per bin in a window of `width_bins` bins centred on each bin."""
    kernel = np.ones(width_bins) / width_bins
    return np.convolve(counts, kernel, mode="same")


def local_lambda(control, depth_ratio, lambda_bg, widths=(5, 25, 50)):
    """MACS's local background (eq. (58.2)): the largest of the genome-wide
    rate and the control's rate in windows of `widths` bins, rescaled to the
    ChIP depth by `depth_ratio` = N_ChIP / N_control."""
    rates = [np.full(len(control), lambda_bg)]
    rates += [window_rate(control, w) * depth_ratio for w in widths]
    return np.max(rates, axis=0)


def poisson_pvalue(counts, rates):
    """P(X >= x) for X ~ Poisson(rate) (eq. (58.1))."""
    return stats.poisson.sf(np.asarray(counts) - 1, rates)

# %% [markdown]
# `np.convolve(..., mode="same")` slides a window of equal weights along the
# counts, so each bin gets the mean count of the window around it.
# `stats.poisson.sf(x - 1, rate)` is $P(X > x - 1) = P(X \ge x)$.

# %%
depth_ratio = chip.sum() / control.sum()
lambda_bg = chip.sum() / n_bins
rates = {"genome-wide rate": np.full(n_bins, lambda_bg),
         "local rate (MACS)": local_lambda(control, depth_ratio, lambda_bg)}
in_gain = np.isin(np.arange(n_bins) // block, gained)
rows, called = [], {}
for name, rate in rates.items():
    p = poisson_pvalue(chip, rate)
    called[name] = testing.bh_adjust(p) < 0.05
    c = called[name]
    rows.append({"background": name, "bins called": c.sum(), "true sites": (c & is_site).sum(),
                 "false calls": (c & ~is_site).sum(), "false calls in gained blocks": (c & ~is_site & in_gain).sum(),
                 "false discovery proportion": (c & ~is_site).sum() / max(c.sum(), 1)})
course.show_table(pd.DataFrame(rows), digits=3)

# %%
start = gained[0] * block - 100
view = np.arange(start, start + 250)
fig, ax = plt.subplots(figsize=(8, 3.6))
ax.bar(view, chip[view], width=1, color=plots.PALETTE["light"], label="ChIP count per bin")
ax.plot(view, rates["genome-wide rate"][view], color=plots.PALETTE["blue"], label="genome-wide rate")
ax.plot(view, rates["local rate (MACS)"][view], color=plots.PALETTE["orange"], label="local rate (MACS)")
for name, colour, height in [("genome-wide rate", "blue", -1.5), ("local rate (MACS)", "orange", -3)]:
    hits = view[called[name][view]]
    ax.plot(hits, np.full(len(hits), height), "|", color=plots.PALETTE[colour], markersize=8)
true_here = view[is_site[view]]
ax.plot(true_here, np.full(len(true_here), -4.5), "v", color=plots.PALETTE["green"], markersize=5, label="true site")
ax.set_xlabel("bin (200 bp)")
ax.set_ylabel("fragments")
ax.set_title("A copy-number gain fools the genome-wide rate, not the local one")
ax.legend(fontsize=7, loc="upper left")
course.show(fig, "local_lambda")

# %% [markdown]
# **What you see.** The middle of the stretch is a block with a fourfold gain.
# The genome-wide rate (blue) is far below its counts, so the test calls many
# bins there (blue ticks under the axis) that hold no binding site. The local
# rate (orange) rises with the control in that block and the false calls
# disappear, while the true sites (green triangles) are still found. In the
# table, the genome-wide rate gives a false discovery proportion far above the
# 5% the [BH](../../../docs/terms/benjamini-hochberg.md) procedure promised, because the Poisson null with one rate is
# wrong. The local rate brings it below 5% (the maximum in eq. (58.2) makes it
# conservative). BH can only control the FDR if the null model is right. Zhang
# et al. (2008) saw the same on real data for the protein FoxA1 without a
# control sample: among 7,000 peaks the estimated FDR was 41% with the
# genome-wide rate and 4% with the local rate.

# %% [markdown]
# ## 2. Sparse background: let the control set the threshold
#
# CUT&RUN and CUT&Tag cut DNA only near the antibody, so the background is
# almost empty: most bins have 0 fragments. That background is not Poisson.
# Stray fragments come in clumps, so a few background bins hold several
# fragments, far more often than a Poisson rate of 0.05 per bin allows. A
# Poisson test then calls every clump.
#
# The fix is to learn how big background clumps get from the **IgG
# control**, which goes through the same steps without a specific antibody.
# For a threshold $t$, count the bins at or above $t$ in the target and in
# the IgG. (Here both have the same background depth; otherwise rescale the
# IgG to the target's background depth first.) The IgG count estimates how
# many of the target's bins are background, which gives an empirical
# false discovery rate (eq. (58.3)):
#
# $$\widehat{\text{FDR}}(t) = \frac{\#\{b : \text{IgG}_b \ge t\}}{\#\{b : \text{target}_b \ge t\}}$$
#
# MACS uses the same idea with p-values: it calls peaks of the control over
# the ChIP ("sample swap") and divides their number by the number of ChIP
# peaks. SEACR (Meers, Tenenbaum and Henikoff 2019), the CUT&RUN [peak caller](../../../docs/terms/peak-calling.md),
# works on blocks of adjacent non-zero bins and picks the threshold from the
# same two curves: in "stringent" mode, where the share of target blocks
# retained relative to IgG blocks is largest. We use the simplest rule: the
# smallest $t$ with $\widehat{\text{FDR}}(t) \le 0.05$.
#
# Some regions give high signal in every experiment, IgG included: repeats,
# rDNA, mitochondrial insertions. ENCODE publishes a **[blacklist](../../../docs/terms/blacklist-and-suspect-list.md)** of such
# regions for ChIP-seq (Amemiya et al. 2019), and Nordin et al. (2023) a
# CUT&RUN **suspect list**, compiled from peaks that keep appearing in
# negative controls. They are removed **before** the threshold is set, because
# they would inflate the IgG counts in eq. (58.3). (SEACR also drops target
# blocks that overlap IgG blocks above its threshold, which catches some of
# them.) We add 40 such "sticky" bins to both samples and assume they are on
# the list.

# %%
def clumpy_background(n, rng):
    """Background whose rate varies from bin to bin (gamma, mean 0.05),
    so fragments come in clumps."""
    return rng.gamma(0.05, 0.05 / 0.05, n)


sparse_sites = rng.choice(n_bins, 300, replace=False)
sparse_signal = np.zeros(n_bins)
sparse_signal[sparse_sites] = rng.uniform(5, 30, 300)
sticky = rng.choice(np.setdiff1d(np.arange(n_bins), sparse_sites), 40, replace=False)
sticky_rate = np.zeros(n_bins)
sticky_rate[sticky] = rng.uniform(8, 20, 40)
target = rng.poisson(clumpy_background(n_bins, rng) + sparse_signal + sticky_rate)
igg = rng.poisson(clumpy_background(n_bins, rng) + sticky_rate)
is_sparse_site = sparse_signal > 0
print(f"target fragments {target.sum():,}, IgG fragments {igg.sum():,}; "
      f"bins with 0 fragments: {np.mean(target == 0):.1%} of the target")

# %%
listed = np.zeros(n_bins, dtype=bool)
listed[sticky] = True                         # the suspect list
thresholds = np.arange(1, 31)
fdr_hat = np.array([np.sum(igg[~listed] >= t) / max(np.sum(target[~listed] >= t), 1) for t in thresholds])
t_star = thresholds[np.argmax(fdr_hat <= 0.05)]

p_global = poisson_pvalue(target, target.sum() / n_bins)
kept_p = np.ones(n_bins)
kept_p[~listed] = testing.bh_adjust(p_global[~listed])
calls = {"Poisson test, genome-wide rate": testing.bh_adjust(p_global) < 0.05,
         "Poisson test, suspect list removed": kept_p < 0.05,
         f"suspect list removed, threshold from the IgG (t = {t_star})": (target >= t_star) & ~listed}
rows = []
for name, c in calls.items():
    rows.append({"rule": name, "bins called": c.sum(), "true sites": (c & is_sparse_site).sum(),
                 "false calls": (c & ~is_sparse_site).sum(), "sticky bins called": c[sticky].sum(),
                 "false discovery proportion": (c & ~is_sparse_site).sum() / max(c.sum(), 1)})
course.show_table(pd.DataFrame(rows), digits=3)

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.semilogy(thresholds, [np.sum(target[~listed] >= t) for t in thresholds], "o-", markersize=3,
            color=plots.PALETTE["blue"], label="target bins >= t")
igg_curve = np.array([np.sum(igg[~listed] >= t) for t in thresholds], dtype=float)
igg_curve[igg_curve == 0] = np.nan                           # log scale: leave out zeros
ax.semilogy(thresholds, igg_curve, "o-", markersize=3, color=plots.PALETTE["grey"], label="IgG bins >= t")
ax.axvline(t_star, color=plots.PALETTE["red"], linestyle="--", label=f"FDR estimate <= 0.05 from t = {t_star}")
ax.set_xlabel("threshold t (fragments per bin)")
ax.set_ylabel("number of bins (log scale)")
ax.set_title("The IgG shows how large background clumps get")
ax.legend(fontsize=8)
course.show(fig, "igg_threshold")

# %% [markdown]
# **What you see.** About 96% of the target's bins are empty. The Poisson
# test with the genome-wide rate calls every sticky bin and many background
# clumps, because a count of 4 or 5 is "impossible" under a Poisson rate this
# small but common in clumpy data. Removing the suspect list takes out the
# sticky bins but leaves the clumps. In the figure, the IgG curve shows how
# often background bins reach each count; where the target has twenty times
# more bins than the IgG, eq. (58.3) is below 0.05. That threshold removes
# most clumps and keeps nearly all true sites.

# %% [markdown]
# ## 3. Is the experiment any good? FRiP, complexity and duplicates
#
# Before peaks are interpreted, ENCODE checks a few numbers (Landt et al.
# 2012) (eq. (58.4)):
#
# $$\text{FRiP} = \frac{\text{fragments in peaks}}{\text{all mapped fragments}}, \qquad \text{NRF} = \frac{\text{distinct fragment positions}}{\text{all mapped fragments}}$$
#
# FRiP measures [enrichment](../../../docs/terms/gene-set-and-enrichment.md): a failed antibody gives the same peaks' worth of
# background and a small FRiP. ENCODE looks closely at experiments with FRiP
# below 1%. This is a flag, not a verdict: a protein with very few binding
# sites has a low FRiP even in a good experiment (Landt et al. 2012). The
# non-redundant fraction NRF measures library complexity: if few DNA molecules
# went into the library, PCR copies the same ones and many reads are
# **duplicates** (same start and end). ENCODE aims for an NRF of at least 0.8
# at 10 million reads; NRF falls as you sequence deeper, so compare it at
# equal depth.
#
# Duplicates are usually removed as PCR copies. But two fragments can also
# share a position by chance, if many fragments come from a short stretch.
# If $N$ fragments land at random on $L$ possible positions, the expected
# number of distinct positions is (eq. (58.5)):
#
# $$E[\text{distinct}] = L\left(1 - e^{-N/L}\right)$$
#
# because each position stays empty with probability
# $(1 - 1/L)^N \approx e^{-N/L}$. In background, $N \ll L$ and duplicates are
# rare. In a strong CUT&Tag peak, the Tn5 enzyme cuts at a few hundred
# accessible positions, so $N$ can exceed $L$ and many duplicates are real
# signal. Murray et al. (2026) found such "biological duplicates" at
# high-signal sites, by tracing equal fragments to different single cells.
# Removing every duplicate therefore flattens the strongest peaks. What to do
# depends on the peak caller: in their tests on H3K27me3, MACS2 agreed best
# with ENCODE when PCR copies were removed, and SEACR when all fragments were
# kept.

# %%
# Saved in the course library as biostat/peaks.py
def frip(counts, peak_bins):
    """Fraction of reads in peaks (eq. (58.4))."""
    return counts[peak_bins].sum() / counts.sum()


def expected_distinct(n_fragments, n_positions):
    """Expected number of distinct positions when n_fragments fall at random
    on n_positions positions (eq. (58.5))."""
    return n_positions * (1 - np.exp(-np.asarray(n_fragments) / n_positions))

# %%
peaks_found = called["local rate (MACS)"]
weak_chip = rng.poisson(2 * bias + 0.15 * enrichment)
print(f"FRiP, good antibody: {frip(chip, peaks_found):.3f}; same peaks, weak antibody: {frip(weak_chip, peaks_found):.3f}")

L = 300
rows = []
for N in [20, 100, 300, 1000, 3000]:
    distinct = [len(np.unique(rng.integers(0, L, N))) for _ in range(200)]
    rows.append({"fragments N": N, "distinct, simulated": np.mean(distinct),
                 "distinct, eq. (58.5)": expected_distinct(N, L), "duplicate share": 1 - np.mean(distinct) / N})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# **What you see.** With a weak antibody the same peaks hold a much smaller
# share of the reads, which FRiP picks up. In the table, a site with 300
# possible cut positions keeps nearly all of 20 fragments after
# de-duplication, but only about 290 of 1,000 and 300 of 3,000: a 150-fold
# difference in signal shrinks to 15-fold. Eq. (58.5) matches the
# simulation. For CUT&Tag, check the duplicate rate in peaks against this
# chance level before removing duplicates; in ChIP-seq, where fragments come
# from random sonication over the whole genome, chance duplicates are rare
# and duplicates are mostly PCR copies.

# %% [markdown]
# ## 4. Do the replicates agree? Top-k overlap and IDR
#
# Real peaks should be strong in both replicates; noise peaks are ranked at
# random. Two ways to see this:
#
# - **Overlap at the top:** for each $k$, the share of the top $k$ peaks of
#   replicate 1 that are also in the top $k$ of replicate 2. It stays high
#   while the list holds real peaks and drops when noise starts.
# - **IDR** (Li et al. 2011, used by ENCODE): turn each replicate's ranks into
#   normal scores $z_{i1}, z_{i2}$ and model the pairs as a mixture of a
#   *reproducible* group, correlated and shifted up, and an
#   *irreproducible* group, independent noise (eq. (58.6)):
#
# $$(z_{i1}, z_{i2}) \sim \pi_1\, N_2\!\left(\begin{pmatrix}\mu\\\mu\end{pmatrix}, \sigma^2\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix}\right) + \pi_0\, N_2(\mathbf 0, \mathbf I), \qquad \text{idr}_i = \frac{\pi_0 f_0(z_i)}{\pi_0 f_0(z_i) + \pi_1 f_1(z_i)}$$
#
# where $\pi_1 = 1 - \pi_0$ is the share of reproducible peaks, $f_1$ and
# $f_0$ are the two densities, and the local idr is the [posterior](../../../docs/terms/prior-and-posterior.md) probability
# that peak $i$ is irreproducible. Ordering peaks by idr and keeping the first
# $k$, the **IDR** is the mean idr of those $k$, just as the FDR is the mean
# local fdr (Module 36). Landt et al. (2012) show ENCODE examples with an IDR
# threshold of 1%; we use 5%.
#
# The published method also re-estimates how ranks map to normal scores
# while fitting (a copula model). Our version maps them once,
# $z = \Phi^{-1}\big(1 - \text{rank}/(n+1)\big)$ with rank 1 the strongest,
# and fits the mixture by EM (Module 51).

# %%
rep1 = rng.poisson(2 * bias + enrichment)
rep2 = rng.poisson(2 * bias + enrichment)
pooled_rate = local_lambda(control, (rep1 + rep2).sum() / control.sum(), (rep1 + rep2).sum() / n_bins)
candidates = np.argsort(poisson_pvalue(rep1 + rep2, pooled_rate), kind="stable")[:3000]   # a relaxed list
print(f"{len(candidates)} candidate bins, {is_site[candidates].sum()} of them true sites")

# %%
# Saved in the course library as biostat/peaks.py
def normal_scores(signal):
    """Ranks (1 = strongest, ties averaged) turned into normal scores."""
    rank = stats.rankdata(-np.asarray(signal))
    return stats.norm.ppf(1 - rank / (len(signal) + 1))


def idr_mixture(z1, z2, n_steps=300):
    """Fit the two-component mixture of eq. (58.6) by EM, with the scores
    held fixed. Returns the fitted parameters and the local idr."""
    pi1, mu, sigma2, rho = 0.3, 2.0, 1.0, 0.8
    for _ in range(n_steps):
        d1, d2 = z1 - mu, z2 - mu
        quad = (d1 ** 2 - 2 * rho * d1 * d2 + d2 ** 2) / (sigma2 * (1 - rho ** 2))
        f1 = np.exp(-quad / 2) / (2 * np.pi * sigma2 * np.sqrt(1 - rho ** 2))
        f0 = np.exp(-(z1 ** 2 + z2 ** 2) / 2) / (2 * np.pi)
        w = pi1 * f1 / (pi1 * f1 + (1 - pi1) * f0)           # P(reproducible | z)
        pi1 = w.mean()
        mu = np.sum(w * (z1 + z2)) / (2 * w.sum())
        sigma2 = np.sum(w * ((z1 - mu) ** 2 + (z2 - mu) ** 2)) / (2 * w.sum())
        rho = np.sum(w * (z1 - mu) * (z2 - mu)) / (sigma2 * w.sum())
    return {"pi1": pi1, "mu": mu, "sigma2": sigma2, "rho": rho, "idr": 1 - w}


def idr_threshold(local_idr, level):
    """Keep peaks in order of local idr while their mean idr (the IDR) stays
    at or below `level`. Returns a boolean mask."""
    order = np.argsort(local_idr)
    running = np.cumsum(local_idr[order]) / np.arange(1, len(order) + 1)
    keep = np.zeros(len(local_idr), dtype=bool)
    keep[order[:np.sum(running <= level)]] = True
    return keep

# %%
z1, z2 = normal_scores(rep1[candidates]), normal_scores(rep2[candidates])
fit = idr_mixture(z1, z2)
keep = idr_threshold(fit["idr"], 0.05)
truth = is_site[candidates]
print(f"fitted share reproducible {fit['pi1']:.2f} (true share among candidates {truth.mean():.2f}); "
      f"mu = {fit['mu']:.2f}, rho = {fit['rho']:.2f}")
print(f"IDR <= 5%: {keep.sum()} peaks kept, {truth[keep].sum()} true, "
      f"false share {1 - truth[keep].mean():.3f}")

order1, order2 = np.argsort(-rep1[candidates], kind="stable"), np.argsort(-rep2[candidates], kind="stable")
ks = np.arange(10, 1501, 10)
overlap = [len(np.intersect1d(order1[:k], order2[:k])) / k for k in ks]

fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
r1, r2 = stats.rankdata(-rep1[candidates]), stats.rankdata(-rep2[candidates])
ax[0].scatter(r1[~keep], r2[~keep], s=6, color=plots.PALETTE["red"], alpha=0.5, label="IDR > 5%")
ax[0].scatter(r1[keep], r2[keep], s=6, color=plots.PALETTE["blue"], label="IDR <= 5%")
ax[0].set_xlabel("rank in replicate 1 (1 = strongest)")
ax[0].set_ylabel("rank in replicate 2")
ax[0].set_title("Reproducible peaks are high in both")
ax[0].legend(fontsize=8)
ax[1].plot(ks, overlap, color=plots.PALETTE["blue"])
ax[1].axvline(is_site[candidates].sum(), color=plots.PALETTE["grey"], linestyle=":", label="number of true sites")
ax[1].set_xlabel("k (top peaks of each replicate)")
ax[1].set_ylabel("share of top k in both")
ax[1].set_title("Agreement falls when noise begins")
ax[1].legend(fontsize=8)
course.show(fig, "replicate_agreement")

# %% [markdown]
# **What you see.** On the left, strong peaks sit near the origin in both
# replicates and pass; weak candidates are scattered and fail (the stripes are
# ties among noise bins with the same count). On the right, the top-k overlap
# climbs to about 0.85 near the number of true sites (dotted line) and then
# falls, as noise enters both lists. (Over all 3,000 candidates it would climb
# back to 1, because the two full lists hold the same bins.) The mixture finds
# a reproducible share close to the true share among the candidates (about
# 0.1), and the peaks kept at IDR 5% are almost all true sites. They are only
# the strongest quarter of the true sites: a weak true site is ranked almost
# at random in a replicate, so it looks irreproducible. IDR is conservative by
# design. IDR uses the **ranks** within each replicate, so it needs a relaxed
# candidate list that includes noise; on a list already cut at a strict
# threshold there is no noise left to model (Landt et al. 2012 give the same
# warning).

# %% [markdown]
# ## 5. When the whole mark changes: spike-in calibration
#
# Normalising by [library size](../../../docs/terms/library-size.md) ([counts per million](../../../docs/terms/tpm-and-cpm.md), CPM) assumes the total
# amount of signal is the same in every sample. Some treatments break that: an
# EZH2 inhibitor lowers H3K27me3 across the whole genome, and the usual
# ChIP-seq normalisation failed to show it (Egan et al. 2016). Every library
# is sequenced to about the same depth, so after CPM the loss is partly
# hidden.
#
# A **spike-in** is a fixed amount of foreign DNA in every sample, so its
# reads measure how much the sample was "diluted" by the target's DNA. In
# CUT&RUN the spike-in comes free: E. coli DNA carried over with the enzyme
# (Meers, Bryson et al. 2019). Egan et al. (2016) added fruit fly chromatin
# instead. The calibrated count of region $r$ is (eq. (58.7)):
#
# $$\tilde K_r = \frac{K_r \cdot c}{S}, \qquad \operatorname{SE}(\log \hat S) \approx \frac{1}{\sqrt S}$$
#
# where $K_r$ is the region's count, $S$ the number of spike-in reads and
# $c$ any constant (the same for all samples). Because $S$ is a Poisson count,
# a sample with only a few hundred spike-in reads has a noisy scale factor:
# with $S = 100$ the scale is uncertain by about 10%.
#
# Below, condition B has half the mark of condition A at every peak.
# Both libraries get 3 million reads; the background and the spike-in DNA
# are the same amount in both.

# %%
n_peaks, n_background = 2000, 20000
amounts = {"A": np.r_[np.full(n_peaks, 40.0), np.full(n_background, 2.0)],
           "B": np.r_[np.full(n_peaks, 20.0), np.full(n_background, 2.0)]}
spike_amount, depth = 2000.0, 3_000_000
libraries = {}
for name, amount in amounts.items():
    total = amount.sum() + spike_amount
    libraries[name] = {"counts": rng.poisson(depth * amount / total),
                       "spike": rng.poisson(depth * spike_amount / total)}
    print(f"{name}: spike-in reads {libraries[name]['spike']:,} "
          f"({libraries[name]['spike'] / depth:.1%} of the library)")

# %%
A, B = libraries["A"], libraries["B"]
cpm = {k: v["counts"] / v["counts"].sum() * 1e6 for k, v in libraries.items()}
calibrated = {k: v["counts"] * 1e4 / v["spike"] for k, v in libraries.items()}
peak = np.arange(n_peaks)
lfc = {"CPM": np.log2((cpm["B"][peak] + 1) / (cpm["A"][peak] + 1)),
       "spike-in": np.log2((calibrated["B"][peak] + 1) / (calibrated["A"][peak] + 1))}
for name, values in lfc.items():
    print(f"median log2(B/A) at peaks, {name}: {np.median(values):.2f}  (truth: -1)")
print(f"SE of log scale, 1/sqrt(S): {1 / np.sqrt(A['spike']):.3f}")

fig, ax = plt.subplots(figsize=(7, 3.4))
for (name, values), colour in zip(lfc.items(), ["grey", "blue"]):
    ax.hist(values, bins=50, alpha=0.6, color=plots.PALETTE[colour], label=name)
ax.axvline(-1, color=plots.PALETTE["red"], linestyle="--", label="truth: half the mark")
ax.set_xlabel("log2 fold change B / A at peaks")
ax.set_ylabel("peaks")
ax.set_title("Library-size normalisation hides a global loss")
ax.legend(fontsize=8)
course.show(fig, "spike_in")

# %% [markdown]
# **What you see.** The true change is $\log_2 0.5 = -1$ at every peak. CPM
# says about $-0.4$: B's library is still 3 million reads, so the
# background takes a larger share and the peaks look less depleted than they
# are. The spike-in reads rise in B (less target DNA dilutes them less), and
# dividing by them recovers $-1$. Use spike-in calibration only when a global
# change is plausible and the spike-in has enough reads; otherwise its noise
# adds to every comparison.

# %% [markdown]
# ## 6. What changed? Choose regions blind to the groups, then test
#
# For differential binding, count fragments per sample in **regions**
# (consensus peaks in DiffBind, Ross-Innes et al. 2012; sliding windows in
# csaw, Lun and Smyth 2016), and test each region with the count models of
# Module 20. Two decisions are specific to binding data.
#
# **Which regions to test.** Calling peaks separately in each group and
# testing the union looks natural. But a region then enters the test
# *because* one group happened to be high, which is a selection that
# depends on the group labels, and the test's null distribution no longer
# holds (Lun and Smyth 2014). Filtering on the **average over all samples**
# does not look at the labels and keeps the test valid (independent
# filtering, Module 20).
#
# **How to report regions.** A broad mark covers many windows. Controlling the
# FDR over windows does not control it over regions: a region with many
# windows has more chances to contain one false window (Lun and Smyth 2014).
# csaw combines the $m$ window p-values of a region with **Simes' method**
# (eq. (58.8)):
#
# $$p_{\text{region}} = \min_{i = 1,\dots,m} \frac{m\, p_{(i)}}{i}$$
#
# where $p_{(1)} \le \dots \le p_{(m)}$ are the sorted window p-values. It
# tests "no window in the region changed" and is valid when the windows are
# positively correlated, as overlapping windows are. BH is then applied to
# the region p-values.
#
# First, the selection problem. 20,000 regions, 3 versus 3 samples, and
# **no true differences**.

# %%
n_regions, groups = 20_000, np.repeat([0, 1], 3)
region_mean = rng.gamma(2, 6, n_regions)
counts = rng.negative_binomial(10, 10 / (10 + region_mean[:, None]), (n_regions, 6))   # NB, dispersion 0.1
log_counts = np.log2(counts + 0.5)
threshold = 15
overall = counts.mean(axis=1) >= threshold
per_group = (counts[:, groups == 0].mean(axis=1) >= threshold) | (counts[:, groups == 1].mean(axis=1) >= threshold)
a, b = log_counts[:, groups == 0], log_counts[:, groups == 1]
pooled_var = (a.var(axis=1, ddof=1) + b.var(axis=1, ddof=1)) / 2             # equal group sizes
with np.errstate(invalid="ignore", divide="ignore"):     # regions with all-zero counts give 0/0
    t_stat = (b.mean(axis=1) - a.mean(axis=1)) / np.sqrt(pooled_var * (1 / 3 + 1 / 3))
p_null = 2 * stats.t.sf(np.abs(t_stat), df=4)                               # two-sample t, 3 + 3 - 2 df
choices = {"average of all six samples >= 15": overall,
           "either group's average >= 15 (peaks called per group)": per_group,
           "  of these, the regions the first rule leaves out": per_group & ~overall}
rows = []
for name, chosen in choices.items():
    rows.append({"regions tested": name, "number": chosen.sum(),
                 "share with p < 0.05 (should be 0.05)": np.mean(p_null[chosen] < 0.05)})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# **What you see.** Choosing on the overall average leaves the p-values
# valid: about 5% fall below 0.05, as they should with no true change.
# Choosing regions where either group is high adds regions near the
# threshold that got in because one group was high by chance. In those added
# regions (last row) the groups differ by selection, and far more than 5% of
# their p-values fall below 0.05; mixed with the rest, they push the whole
# list above 5%. A [t-test](../../../docs/terms/t-test.md) on log counts stands in for the [NB](../../../docs/terms/negative-binomial-distribution.md) [GLM](../../../docs/terms/generalised-linear-model.md) of Module 20
# here; the selection problem is the same for any test.
#
# Now regions of 1 to 12 windows, windows correlated within a region, and 50
# truly changed regions that are broad (8 to 12 windows). We compare
# reporting every region with at least one significant window (BH over
# windows) with Simes then BH over regions, averaged over 50 data sets.

# %%
# Saved in the course library as biostat/peaks.py
def simes(pvalues):
    """Simes' combined p-value for one region (eq. (58.8))."""
    p = np.sort(np.asarray(pvalues))
    m = len(p)
    return np.min(m * p / np.arange(1, m + 1))

# %%
def region_study(rng, n_regions=1000, n_changed=50):
    size = rng.integers(1, 13, n_regions)
    changed = np.zeros(n_regions, dtype=bool)
    changed[:n_changed] = True
    size[changed] = rng.integers(8, 13, n_changed)
    region_of = np.repeat(np.arange(n_regions), size)
    shared = rng.normal(0, 1, n_regions)[region_of]
    z = np.sqrt(0.5) * shared + np.sqrt(0.5) * rng.normal(0, 1, len(region_of)) + 3.0 * changed[region_of]
    p = 2 * stats.norm.sf(np.abs(z))
    window_hits = testing.bh_adjust(p) < 0.05
    by_window = np.bincount(region_of, weights=window_hits, minlength=n_regions) > 0
    p_region = np.array([simes(p[region_of == r]) for r in range(n_regions)])
    by_simes = testing.bh_adjust(p_region) < 0.05
    fdp = lambda calls: np.sum(calls & ~changed) / max(calls.sum(), 1)
    return {"BH over windows, report regions": fdp(by_window), "Simes per region, then BH": fdp(by_simes),
            "regions found (windows)": by_window[changed].sum(), "regions found (Simes)": by_simes[changed].sum()}


results = pd.DataFrame([region_study(rng) for _ in range(50)])
course.show_table(results.mean().to_frame("mean over 50 data sets").T, digits=3)

# %% [markdown]
# **What you see.** BH over windows controls the share of false
# **windows**, but the changed regions are broad and contribute hundreds of
# true windows, so the few false windows, each in a different small region,
# become a large share of the **regions** reported. Simes then BH keeps the
# region-level [false discovery proportion](../../../docs/terms/false-discovery-proportion.md) near 5%. It finds fewer of the 50
# changed regions, the price of a promise that holds for the unit being
# reported. Report the unit you control the error for.

# %% [markdown]
# ## What to take away
#
# 1. A peak test is only as good as its background: use a local rate from
#    a control (eq. (58.2)), or BH's promise does not hold.
# 2. For sparse CUT&RUN and CUT&Tag data, set the threshold from the IgG
#    control (eq. (58.3)) and remove blacklist or suspect-list regions.
# 3. Check FRiP and complexity first. In CUT&Tag, many duplicates at strong
#    peaks arise by chance (eq. (58.5)); removing them flattens real signal.
# 4. Judge replicates by rank agreement; IDR (eq. (58.6)) needs a relaxed
#    candidate list.
# 5. When the whole mark may change, calibrate with spike-in reads
#    (eq. (58.7)); library-size normalisation hides global changes.
# 6. Choose regions for differential testing without the group labels, and
#    combine windows into regions with Simes (eq. (58.8)) before BH.
#
# ## Sources
#
# - Amemiya HM, Kundaje A, Boyle AP (2019). The ENCODE Blacklist: identification of problematic regions of the genome. *Scientific Reports* 9:9354. [doi](https://doi.org/10.1038/s41598-019-45839-z)
# - Egan B, et al. (2016). An alternative approach to ChIP-Seq normalization enables detection of genome-wide changes in histone H3 lysine 27 trimethylation upon EZH2 inhibition. *PLoS One* 11(11):e0166438. [doi](https://doi.org/10.1371/journal.pone.0166438)
# - Landt SG, et al. (2012). ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia. *Genome Research* 22(9):1813-1831. [doi](https://doi.org/10.1101/gr.136184.111)
# - Li Q, Brown JB, Huang H, Bickel PJ (2011). Measuring reproducibility of high-throughput experiments. *Annals of Applied Statistics* 5(3):1752-1779. [doi](https://doi.org/10.1214/11-AOAS466)
# - Lun ATL, Smyth GK (2014). De novo detection of differentially bound regions for ChIP-seq data using peaks and windows: controlling error rates correctly. *Nucleic Acids Research* 42(11):e95. [doi](https://doi.org/10.1093/nar/gku351)
# - Lun ATL, Smyth GK (2016). csaw: a Bioconductor package for differential binding analysis of ChIP-seq data using sliding windows. *Nucleic Acids Research* 44(5):e45. [doi](https://doi.org/10.1093/nar/gkv1191)
# - Meers MP, Bryson TD, Henikoff JG, Henikoff S (2019). Improved CUT&RUN chromatin profiling tools. *eLife* 8:e46314. [doi](https://doi.org/10.7554/eLife.46314)
# - Meers MP, Tenenbaum D, Henikoff S (2019). Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. *Epigenetics & Chromatin* 12:42. [doi](https://doi.org/10.1186/s13072-019-0287-4)
# - Murray JD, et al. (2026). Systematic benchmarking of CUT&Tag improves the reliability and reproducibility of chromatin analysis. *Cell Reports Methods* 6(8):101499. [doi](https://doi.org/10.1016/j.crmeth.2026.101499)
# - Nordin A, Zambanini G, Pagella P, Cantu C (2023). The CUT&RUN suspect list of problematic regions of the genome. *Genome Biology* 24:185. [doi](https://doi.org/10.1186/s13059-023-03027-3)
# - Ross-Innes CS, et al. (2012). Differential oestrogen receptor binding is associated with clinical outcome in breast cancer. *Nature* 481(7381):389-393. [doi](https://doi.org/10.1038/nature10730)
# - Zhang Y, et al. (2008). Model-based analysis of ChIP-Seq (MACS). *Genome Biology* 9:R137. [doi](https://doi.org/10.1186/gb-2008-9-9-r137)
#
# **Next:** [Applied 24 GWAS association](24_gwas_association.ipynb).
