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
# # Applied 43: Fine-mapping, colocalisation, and heritability
#
# **Curriculum link:** `stats.md` -> Topic 43, equations (43.1)-(43.8)
# ([Topic 43](../../../stats.md#topic-43-fine-mapping-colocalisation-and-heritability))
# **Core modules used:** 24 ([GWAS](../../../glossary.md#gwas)), 33 ([Bayes factors](../../../glossary.md#bayes-factor)), 32 (instruments), 08 (selection)
#
# **Next:** [Applied 44 Power and design for omics](44_power_and_design_for_omics.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | GWAS summary statistics at a locus, an eQTL study for [colocalisation](../../../glossary.md#colocalisation), genome-wide LD scores |
# | **Here** | a 60-SNP locus with strong [LD](../../../glossary.md#linkage-disequilibrium) and one causal variant; a polygenic genome of 2,000 [SNPs](../../../glossary.md#snp); 30 MR instruments |
#
# **What Applied 24 left unfinished.** A GWAS hit is a region, not a variant;
# a shared hit is not a shared cause; and a significant effect estimate is too
# large.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | approximate Bayes factors, PIPs and [credible sets](../../../glossary.md#fine-mapping-and-credible-set), eq. (43.1)-(43.3) | vectorised per-SNP regression |
# | colocalisation, eq. (43.4) | combining Bayes factors across traits |
# | LD score regression, eq. (43.5)-(43.6) | regressing [chi-square](../../../glossary.md#chi-square-distribution) on LD scores |
# | MR-Egger and weighted median, eq. (43.7) | weighted regression, weighted median |
# | the winner's curse, eq. (43.8) | selection on significance |
#
# **Where this fits.** Applied 24 found associated loci. This module asks
# which variant is causal (Bayes factors, Module 33), whether two traits share
# it, how heritable a trait is, and why discovery [effect sizes](../../../glossary.md#effect-size) are inflated
# (Module 08).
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
import statsmodels.api as sm

OUT = setup("43_advanced_statistical_genetics")
rng = np.random.default_rng(43)

# %% [markdown]
# ## 1. A locus with LD and one causal variant
#
# **What this cell does.** Simulates 2,000 people at 60 neighbouring SNPs with
# strong LD (correlated latent haplotypes), a trait caused only by SNP 30, and
# runs the per-SNP regression. **Output:** a locus plot coloured by $r^2$ with
# the causal SNP.

# %%
n, P = 2000, 60
def genotypes(n_, P_, rho, rng=rng):
    def hap():
        z = np.empty((n_, P_)); z[:, 0] = rng.normal(size=n_)
        for k in range(1, P_):
            z[:, k] = rho * z[:, k - 1] + np.sqrt(1 - rho ** 2) * rng.normal(size=n_)
        return (z > 0.3).astype(float)
    return hap() + hap()
Gm = genotypes(n, P, 0.95)
causal = 29
y1 = 0.12 * (Gm[:, causal] - Gm[:, causal].mean()) + rng.normal(size=n)
def marginal(Gx, y_):
    Gc = Gx - Gx.mean(0); yc = y_ - y_.mean()
    b = Gc.T @ yc / (Gc ** 2).sum(0); res = yc[:, None] - Gc * b
    s = np.sqrt((res ** 2).sum(0) / (len(y_) - 2) / (Gc ** 2).sum(0)); return b, s
b1, s1 = marginal(Gm, y1); p1 = 2 * st.norm.sf(np.abs(b1 / s1))
r2c = np.corrcoef(Gm.T)[causal] ** 2
fig, ax = plt.subplots(figsize=(7, 3.6))
sc_ = ax.scatter(np.arange(1, P + 1), -np.log10(p1), c=r2c, cmap="plasma", vmin=0, vmax=1, s=30)
fig.colorbar(sc_, ax=ax, label="r^2 with causal SNP"); ax.axvline(causal + 1, ls=":", color="black")
ax.set_xlabel("SNP position"); ax.set_ylabel("-log10 p"); ax.set_title(f"Lead SNP: {np.argmin(p1) + 1}; causal SNP: {causal + 1}")
show(fig, "locus")

# %% [markdown]
# **What you see.** A tower of significant SNPs, coloured by their LD with
# the causal one; the lead SNP may or may not be the causal SNP.
#
# ## 2. Fine-mapping: PIPs and a credible set
#
# For each SNP, the approximate Bayes factor (eq. (43.1)) under a prior
# $\beta\sim\mathcal N(0, W)$ is
#
# $$\text{ABF} = \sqrt{\frac{s^2}{s^2+W}}\exp\!\Big(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\Big)$$
#
# where $\hat\beta$ and $s$ are the SNP's estimate and [standard error](../../../glossary.md#standard-error) and $W$
# the prior [variance](../../../glossary.md#variance) of true effects ($0.15^2$ here). Assuming exactly one
# causal variant, the [posterior](../../../glossary.md#prior-and-posterior) inclusion probability (eq. (43.2)) is
# $\text{PIP}_j = \text{ABF}_j/\sum_k \text{ABF}_k$, and the 95% credible set
# (eq. (43.3)) is the smallest set of SNPs whose PIPs sum to at least 0.95.
#
# **What this cell does.** Computes ABFs (on the log scale to avoid overflow),
# PIPs and the credible set. **Output:** a figure.

# %%
W = 0.15 ** 2
def log_abf(b, s):
    return 0.5 * np.log(s ** 2 / (s ** 2 + W)) + W / (s ** 2 + W) * b ** 2 / (2 * s ** 2)     # (43.1)
la1 = log_abf(b1, s1); pip = np.exp(la1 - la1.max()); pip /= pip.sum()                  # (43.2)
order = np.argsort(-pip); cs = order[: np.searchsorted(np.cumsum(pip[order]), 0.95) + 1]  # (43.3)
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.bar(np.arange(1, P + 1), pip, color=[COLORS["red"] if j in cs else COLORS["grey"] for j in range(P)])
ax.axvline(causal + 1, ls=":", color="black"); ax.set_xlabel("SNP position"); ax.set_ylabel("PIP")
ax.set_title(f"95% credible set: {len(cs)} SNPs (red); contains the causal SNP: {causal in cs}")
show(fig, "pip")

# %% [markdown]
# **What you see.** Probability is spread over the SNPs in tight LD with the
# causal one; the credible set is the honest answer. Its 95% claim holds only
# if there is exactly one causal variant (SuSiE and FINEMAP relax this).
#
# ## 3. Colocalisation
#
# Do two traits (say a disease and a gene's expression) share a causal
# variant? Five hypotheses: neither ($H_0$), only trait 1 ($H_1$), only trait 2
# ($H_2$), both with different variants ($H_3$), both with the same variant
# ($H_4$). With per-SNP Bayes factors and prior probabilities $p_1$, $p_2$
# (a SNP is causal for one trait) and $p_{12}$ (for both), eq. (43.4) gives
# $\Pr(H_4\mid\text{data}) \propto p_{12}\sum_j \text{ABF}^{(1)}_j\text{ABF}^{(2)}_j$;
# the others are $H_1 \propto p_1\sum_j\text{ABF}^{(1)}_j$,
# $H_2 \propto p_2\sum_j\text{ABF}^{(2)}_j$,
# $H_3 \propto p_1p_2\big(\sum_j\text{ABF}^{(1)}_j\sum_k\text{ABF}^{(2)}_k - \sum_j\text{ABF}^{(1)}_j\text{ABF}^{(2)}_j\big)$
# and $H_0 \propto 1$.
#
# **What this cell does.** Simulates an expression trait caused (a) by the
# same SNP 30 or (b) by SNP 45, and computes the five posteriors with
# $p_1 = p_2 = 10^{-4}$, $p_{12} = 10^{-5}$. **Output:** a figure.

# %%
def coloc(la_a, la_b, p1_=1e-4, p2_=1e-4, p12=1e-5):
    m_ = max(la_a.max(), la_b.max())
    A, B = np.exp(la_a - m_), np.exp(la_b - m_); sc = np.exp(-m_)          # rescaled to avoid overflow
    h = np.array([sc * sc, p1_ * A.sum() * sc, p2_ * B.sum() * sc, p1_ * p2_ * (A.sum() * B.sum() - (A * B).sum()), p12 * (A * B).sum()])
    return h / h.sum()
post = {}
for lab, snp in [("same causal SNP", causal), ("different SNP (45)", 44)]:
    y2 = 0.15 * (Gm[:, snp] - Gm[:, snp].mean()) + rng.normal(size=n)
    b2, s2 = marginal(Gm, y2); post[lab] = coloc(la1, log_abf(b2, s2))
fig, ax = plt.subplots(figsize=(6.5, 3.4))
xp = np.arange(5)
for j, (lab, v) in enumerate(post.items()):
    ax.bar(xp + (j - 0.5) * 0.35, v, 0.35, color=COLORS[["green", "orange"][j]], label=lab)
ax.set_xticks(xp, ["H0", "H1", "H2", "H3", "H4 (shared)"]); ax.set_ylabel("posterior probability"); ax.legend(fontsize=8)
ax.set_title("Colocalisation (43.4)")
show(fig, "coloc")

# %% [markdown]
# **What you see.** With a shared causal SNP, $H_4$ dominates. With a
# different SNP 15 positions away, weight moves to $H_3$ (distinct causal
# variants), though in strong LD the two can be hard to separate: two
# overlapping GWAS towers are not evidence of a shared cause.
#
# ## 4. Polygenicity or confounding? LD score regression
#
# Eq. (43.5)-(43.6):
# $\mathbb E[\chi^2_j] = \frac{Nh^2}{M}\ell_j + 1 + Na$ and
# $\hat h^2 = \frac{M}{N}\times\text{slope}$, where $\chi^2_j$ is SNP $j$'s
# association statistic, $\ell_j = \sum_k r^2_{jk}$ its LD score (how much it
# tags), $N$ the sample size, $M$ the number of SNPs, $h^2$ the SNP
# [heritability](../../../glossary.md#heritability) and $a$ [confounding](../../../glossary.md#confounder). Polygenic signal raises the slope;
# confounding raises the intercept.
#
# **What this cell does.** Simulates 3,000 people and 2,000 SNPs in 100
# blocks with different LD strengths, a trait with heritability 0.3 spread over
# all SNPs, computes LD scores and $\chi^2$, and regresses one on the other.
# **Output:** a figure.

# %%
N4, M4, blk = 3000, 2000, 20
G4 = np.hstack([genotypes(N4, blk, rng.uniform(0, 0.95)) for _ in range(M4 // blk)])
G4s = (G4 - G4.mean(0)) / G4.std(0)
beta4 = rng.normal(0, np.sqrt(0.3 / M4), M4)
y4 = G4s @ beta4 + rng.normal(0, np.sqrt(0.7), N4)
z4 = G4s.T @ (y4 - y4.mean()) / np.sqrt(N4 * y4.var()); chi2 = z4 ** 2 * 1.0
ld = np.concatenate([(np.corrcoef(G4s[:, b * blk:(b + 1) * blk].T) ** 2).sum(1) for b in range(M4 // blk)])
fit = sm.OLS(chi2, sm.add_constant(ld)).fit(); icpt, slope = fit.params
bins = np.digitize(ld, np.quantile(ld, np.linspace(0.05, 0.95, 19)))
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.scatter([ld[bins == k].mean() for k in range(20)], [chi2[bins == k].mean() for k in range(20)], color=COLORS["blue"], s=25, label="mean chi-square per LD-score bin")
xs = np.linspace(ld.min(), ld.max(), 50); ax.plot(xs, icpt + slope * xs, color=COLORS["red"], label=f"intercept {icpt:.2f}, slope {slope:.4f}")
ax.set_xlabel("LD score"); ax.set_ylabel("mean chi-square"); ax.legend(fontsize=8)
ax.set_title(f"h2 estimate = M/N x slope = {M4 / N4 * slope:.2f} (truth 0.3)")
show(fig, "ldsc")

# %% [markdown]
# **What you see.** SNPs that tag more of their neighbours have larger
# $\chi^2$: the slope. The intercept is near 1 (no confounding), and the slope
# recovers a heritability near 0.3 (noisily, with only 2,000 SNPs). Genomic
# inflation $\lambda_{GC}$ (Applied 24) would be above 1 here too; LDSC tells
# polygenicity (slope) from confounding (intercept).
#
# ## 5. Mendelian randomisation with invalid instruments
#
# IVW (eq. (24.9)) assumes every instrument is valid. MR-Egger (eq. (43.7))
# fits $\hat\beta_j = \beta_0 + \beta\hat\gamma_j + \epsilon_j$ (weighted by
# $1/\sigma_j^2$), where $\hat\gamma_j$ is instrument $j$'s effect on the
# exposure, $\hat\beta_j$ its effect on the outcome, $\beta$ the causal effect
# and the intercept $\beta_0$ the average direct (pleiotropic) effect. The
# weighted median of the ratios $\hat\beta_j/\hat\gamma_j$ is consistent if at
# least half the weight comes from valid instruments.
#
# **What this cell does.** 30 instruments, true causal effect 0.3; 10 of them
# also affect the outcome directly (positive pleiotropy). Compares IVW,
# MR-Egger and the weighted median. **Output:** a figure.

# %%
J = 30; gam = rng.uniform(0.05, 0.2, J); se_y = np.full(J, 0.01)
pleio = np.where(np.arange(J) < 10, rng.uniform(0.02, 0.05, J), 0.0)
bY = 0.3 * gam + pleio + rng.normal(0, se_y); gX = gam + rng.normal(0, 0.005, J)
w_ = 1 / se_y ** 2
ivw = np.sum(w_ * gX * bY) / np.sum(w_ * gX ** 2)
egger = sm.WLS(bY, sm.add_constant(gX), weights=w_).fit()
ratio = bY / gX; wr = gX ** 2 / se_y ** 2; o_ = np.argsort(ratio); cw = np.cumsum(wr[o_]) / wr.sum()
wmed = ratio[o_][np.searchsorted(cw, 0.5)]
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.scatter(gX, bY, c=np.where(pleio > 0, COLORS["red"], COLORS["blue"]), s=25)
xs = np.linspace(0, 0.21, 10)
ax.plot(xs, 0.3 * xs, "k--", label="truth 0.30"); ax.plot(xs, ivw * xs, color=COLORS["orange"], label=f"IVW {ivw:.2f}")
ax.plot(xs, egger.params[0] + egger.params[1] * xs, color=COLORS["green"], label=f"MR-Egger {egger.params[1]:.2f} (intercept p = {egger.pvalues[0]:.1e})")
ax.plot(xs, wmed * xs, color=COLORS["purple"], label=f"weighted median {wmed:.2f}")
ax.set_xlabel("instrument effect on exposure"); ax.set_ylabel("instrument effect on outcome"); ax.legend(fontsize=7)
ax.set_title("Red instruments are pleiotropic")
show(fig, "mendelian_randomisation")

# %% [markdown]
# **What you see.** IVW is pulled upward by the pleiotropic instruments.
# MR-Egger's intercept flags the directional pleiotropy and its slope moves
# towards the truth (with a wide interval); the weighted median, relying on the
# valid majority, is closest. Report all of them and compare.
#
# ## 6. The winner's curse
#
# An effect estimated in the same data that declared it significant is
# [biased](../../../glossary.md#bias) away from 0 (eq. (43.8)):
#
# $$\mathbb E[\hat\beta\mid|\hat\beta|>c] \approx \beta + s\frac{\phi(c/s - \beta/s)}{1-\Phi(c/s-\beta/s)}$$
#
# where $\beta$ is the true effect, $s$ the standard error, $c$ the
# significance threshold on the effect scale and $\phi$, $\Phi$ the standard
# normal density and cdf (the formula ignores the negligible lower tail).
#
# **What this cell does.** 100,000 replicate estimates of a true effect 0.05
# with SE 0.02; keeps those passing $|z| > 3$ and compares their mean with the
# truth and the formula. **Output:** a figure.

# %%
beta_t, se_, c_ = 0.05, 0.02, 3 * 0.02
est = rng.normal(beta_t, se_, 100000); sel = np.abs(est) > c_
a_ = c_ / se_ - beta_t / se_; formula = beta_t + se_ * st.norm.pdf(a_) / st.norm.sf(a_)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
b_ = np.linspace(-0.04, 0.14, 73)
ax.hist(est[~sel], b_, color=COLORS["grey"], label="not significant"); ax.hist(est[sel], b_, color=COLORS["red"], label="significant (|z| > 3)")
for v, ls, lab in [(beta_t, "-", "truth 0.050"), (est[sel].mean(), "--", f"mean if significant {est[sel].mean():.3f}"), (formula, ":", f"(43.8) {formula:.3f}")]:
    ax.axvline(v, color="black", ls=ls, label=lab)
ax.set_xlabel("estimated effect"); ax.set_ylabel("replicates"); ax.legend(fontsize=7); ax.set_title(f"Only {sel.mean():.0%} pass, and they overestimate")
show(fig, "winners_curse")

# %% [markdown]
# **What you see.** Only the estimates that happened to come out large pass
# the threshold; their average is well above the truth, as (43.8) predicts.
# A replication powered on the discovery estimate will be underpowered.
#
# # Problems
#
# ## Problem 1: An approximate Bayes factor
#
# **Your task.** Compute the ABF (eq. (43.1)) for $\hat\beta = 0.1$,
# $s = 0.02$, $W = 0.15^2$.
#
# **What you should see.** About $2.85\times10^4$.

# %%
with exercise():
    b_1, s_1 = 0.1, 0.02
    print(f"ABF = {np.exp(log_abf(b_1, ___)):.3g}")
## SOLUTION (uncomment to check)
# b_1, s_1 = 0.1, 0.02
# print(f"ABF = {np.exp(log_abf(b_1, s_1)):.3g}")

# %% [markdown]
# **Explanation.** $z = 5$ gives $e^{0.98\times12.5}$ from the exponential
# term, discounted by $\sqrt{s^2/(s^2+W)} = 0.13$ for the vague alternative.
#
# ## Problem 2: Build a credible set
#
# **Your task.** PIPs sorted from largest are 0.5, 0.3, 0.1, 0.05, 0.05. How
# many SNPs are in the 95% credible set (eq. (43.3))?
#
# **What you should see.** 4.

# %%
with exercise():
    pips = np.array([0.5, 0.3, 0.1, 0.05, 0.05])
    print("credible set size:", np.searchsorted(np.cumsum(pips).round(10), ___) + 1)
## SOLUTION (uncomment to check)
# pips = np.array([0.5, 0.3, 0.1, 0.05, 0.05])
# print("credible set size:", np.searchsorted(np.cumsum(pips).round(10), 0.95) + 1)

# %% [markdown]
# **Explanation.** Cumulative sums 0.5, 0.8, 0.9, 0.95: four SNPs reach 95%.
# (The sums are rounded because floating-point addition can land a hair under 0.95.)
#
# ## Problem 3: Heritability from an LDSC slope
#
# **Your task.** $M = 10^6$ SNPs, $N = 10^5$ people, slope 0.03. Compute
# $\hat h^2$ (eq. (43.6)).
#
# **What you should see.** 0.30.

# %%
with exercise():
    M_, N_, slope_ = 1e6, 1e5, 0.03
    print(f"h2 = {M_ / ___ * slope_:.2f}")
## SOLUTION (uncomment to check)
# M_, N_, slope_ = 1e6, 1e5, 0.03
# print(f"h2 = {M_ / N_ * slope_:.2f}")

# %% [markdown]
# **Explanation.** The slope is the per-LD-score increase in $\chi^2$, which
# scales with $Nh^2/M$.
#
# ## What to take away
#
# 1. Report credible sets with PIPs, not a lead SNP; check the
#    single-causal-variant assumption.
# 2. Overlapping signals are not shared causes; colocalise.
# 3. LDSC separates polygenicity (slope) from confounding (intercept).
# 4. With possibly invalid instruments, compare IVW, MR-Egger and median
#    [estimators](../../../glossary.md#estimator).
# 5. Discovery effect sizes are inflated; shrink them before planning
#    replication.
#
# **Next:** [Applied 44](44_power_and_design_for_omics.ipynb).
