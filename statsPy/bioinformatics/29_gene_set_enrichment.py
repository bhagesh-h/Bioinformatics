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
# # Applied 29: Functional enrichment and pathway statistics
#
# **Curriculum link:** Topic 29, equations (29.1)-(29.7)
# ([Topic 29](../../../docs/topics/topic-29-functional-enrichment-and-pathway-statistics.md))
# **Core modules used:** 01 ([design effect](../../../docs/terms/design-effect.md)), 07 ([permutation](../../../docs/terms/permutation-test.md)), 08 (multiplicity), 20 (differential expression)
#
# **Reading order:** step 62 of 72, about 60 minutes.
# **Next:** [Applied 30 Networks and multi-omics](30_networks_and_multiomics.ipynb).
#

# %% [markdown]
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | MSigDB Hallmark or GO sets applied to an RNA-seq comparison |
# | **Here** | 2,000 genes, 10 vs 10 samples, 20 [gene sets](../../../docs/terms/gene-set-and-enrichment.md) of 50 genes; 2 sets truly changed; 6 sets co-regulated but unchanged |
#
# **The single most important fact.** Genes in a pathway are correlated, so
# they are not independent evidence. Tests that assume [independence](../../../docs/terms/independence-of-observations.md) find
# "enriched" pathways in pure noise.
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | over-representation analysis, eq. (29.1), and the universe | `st.hypergeom` |
# | self-contained versus competitive nulls, eq. (29.2)-(29.3) | permuting samples versus genes |
# | the inter-gene [correlation](../../../docs/terms/correlation.md) [VIF](../../../docs/terms/variance-inflation-factor.md), eq. (29.5) | simulation of a test's error rate |
# | the GSEA running-sum enrichment score, eq. (29.4) | cumulative sums |
# | the normalised score, the GSEA [FDR](../../../docs/terms/false-discovery-rate.md) and the leading edge, eqs. (29.6)-(29.7) | one set of permutations for all sets |
# | detectability [bias](../../../docs/terms/bias.md) | [power](../../../docs/terms/power.md) by gene length |
#
# **Where this fits.** Differential expression (Applied 20) produces a gene
# list; enrichment asks which pathways it points to. The key statistical issue
# is the design effect of Module 01 again, now among correlated genes.
#

# %% [markdown]
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show` and the checker
# `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("29_gene_set_enrichment")
rng = np.random.default_rng(29)

# %% [markdown]
# ## 1. Expression with co-regulated gene sets
#
# **What this cell does.** Simulates 2,000 genes x 20 samples (10 per group).
# Gene sets are blocks of 50 genes. Sets 1-2: 20 of their genes shift by 0.8 SD
# in group 2 (real enrichment). Sets 3-8: genes share a common factor
# (correlation about 0.3) but do not change (co-regulated nulls). Other sets:
# independent, unchanged. Computes a t statistic per gene and each set's mean
# inter-gene correlation. **Output:** a figure.

# %%
G, n, m = 2000, 20, 50; grp = np.repeat([0, 1], 10); nsets = 20
sets = [np.arange(k * m, (k + 1) * m) for k in range(nsets)]
def simulate(shift=True, rho=0.3):
    E = rng.normal(size=(n, G))
    for k in range(2, 8):                                                 # co-regulated sets
        E[:, sets[k]] = np.sqrt(rho) * rng.normal(size=(n, 1)) + np.sqrt(1 - rho) * E[:, sets[k]]
    if shift:
        for k in (0, 1):
            E[np.ix_(grp == 1, sets[k][:20])] += 0.8
    return E
E = simulate()
tstat = st.ttest_ind(E[grp == 1], E[grp == 0], axis=0).statistic
def mean_corr(Eg):
    C = np.corrcoef(Eg.T); return C[np.triu_indices(len(C), 1)].mean()
rbar = np.array([mean_corr(E[np.ix_(grp == 0, s)]) for s in sets])      # within-group, so the shift does not count
kind = np.array(["changed"] * 2 + ["co-regulated null"] * 6 + ["independent null"] * 12)
colmap = {"changed": COLORS["red"], "co-regulated null": COLORS["orange"], "independent null": COLORS["grey"]}
fig, ax = plt.subplots(figsize=(8, 3.4))
ax.bar(range(1, nsets + 1), rbar, color=[colmap[k] for k in kind])
for k, c in colmap.items():
    ax.bar(0, 0, color=c, label=k)
ax.set_xlabel("gene set"); ax.set_ylabel("mean inter-gene correlation"); ax.legend(fontsize=8); ax.set_xticks(range(1, nsets + 1))
ax.set_title("Some sets are co-regulated")
show(fig, "set_correlation")

# %% [markdown]
# **What you see.** Sets 3-8 have a mean within-set correlation around 0.3;
# the others are near 0. Correlation is estimated within one group so that the
# real shift in sets 1-2 does not inflate it.
#

# %% [markdown]
# ### Example 1: Redundant sets
#
# **Goal.** Two significant pathways have 50 and 40 genes and share 30.
# Compute their Jaccard overlap $|A\cap B|/|A\cup B|$.

# %%
a3, b3, both = 50, 40, 30
print(f"Jaccard = {both / (a3 + b3 - both):.2f}")

# %% [markdown]
# **What you see.** 0.50: largely the same finding, reported twice.
#
# **Why.** Report leading-edge genes and collapse overlapping sets;
# pathway names are not independent discoveries.
#

# %% [markdown]
# ## 2. Over-representation analysis and the universe
#
# With $N$ genes in the universe, $K$ in the set, $n$ in the significant list
# and $k$ in the overlap (eq. (29.1)):
#
# $$\Pr(X=k) = \frac{\binom{K}{k}\binom{N-K}{n-k}}{\binom{N}{n}},\qquad p = \Pr(X\ge k)$$
#
# The universe must be the genes that **could have been detected and tested**.
# A larger $N$ lowers the expected overlap $nK/N$ and makes every overlap look
# more surprising.
#
# **What this cell does.** Takes genes with $|t| > 2.1$ ($p < 0.05$) as the
# list, and computes ORA [p-values](../../../docs/terms/p-value.md) with the correct universe (2,000 tested
# genes) and with a genome-sized one (20,000). **Output:** a figure.

# %%
sig = np.abs(tstat) > 2.1
def ora_p(N_univ):
    return np.array([st.hypergeom.sf(np.sum(sig[s]) - 1, N_univ, m, sig.sum()) for s in sets])   # P(X >= k)
p_ok, p_big = ora_p(G), ora_p(20000)
fig, ax = plt.subplots(figsize=(8, 3.6))
ax.bar(np.arange(1, nsets + 1) - 0.2, -np.log10(p_ok), 0.4, color=[colmap[k] for k in kind], label="universe = 2,000 tested genes")
ax.bar(np.arange(1, nsets + 1) + 0.2, -np.log10(p_big), 0.4, color="none", edgecolor="black", label="universe = 20,000 genes")
ax.axhline(-np.log10(0.05 / nsets), ls="--", color=COLORS["blue"], label="Bonferroni over 20 sets")
ax.set_xlabel("gene set"); ax.set_ylabel("-log10 ORA p"); ax.legend(fontsize=8); ax.set_xticks(range(1, nsets + 1))
ax.set_title("A too-large universe makes everything look enriched")
show(fig, "ora_universe")

# %% [markdown]
# **What you see.** With the correct universe the two changed sets stand out.
# With a 20,000-gene universe every set with a few significant genes looks
# enriched, just from the arithmetic of (29.1).
#

# %% [markdown]
# ### Example 2: A hypergeometric p-value
#
# **Goal.** $N = 100$ genes, a set of $K = 10$, a list of $n = 20$, and
# an overlap of $k = 5$. Compute $p = \Pr(X \ge 5)$ (eq. (29.1)); what overlap
# is expected by chance?

# %%
N1, K1, n1, k1 = 100, 10, 20, 5
print(f"expected overlap {n1 * K1 / N1:.0f};  p = {st.hypergeom.sf(k1 - 1, N1, K1, n1):.4f}")

# %% [markdown]
# **What you see.** Expected 2; $p = 0.0255$.
#
# **Why.** "sf(k - 1)" / "lower.tail = FALSE at k - 1" gives
# $\Pr(X \ge k)$; forgetting the $-1$ gives $\Pr(X > k)$.
#

# %% [markdown]
# ## 3. Correlation breaks the naive competitive test
#
# Two different nulls (eq. (29.2)-(29.3)):
# $H_0^{\text{self}}$: no gene in the set is associated with the phenotype;
# $H_0^{\text{comp}}$: genes in the set are no more associated than genes
# outside it. A naive competitive test treats the set's $m$ statistics as
# independent: $z = \sqrt m\,(\bar t_S - \bar t)/s_t$, with $\bar t_S$ the set's
# mean $t$, $\bar t$ and $s_t$ the mean and SD over all genes. Correlation
# inflates the [variance](../../../docs/terms/variance.md) of $\bar t_S$ by (eq. (29.5))
#
# $$\mathrm{VIF} = 1 + (m-1)\bar\rho$$
#
# where $\bar\rho$ is the mean inter-gene correlation; CAMERA divides by
# $\sqrt{\mathrm{VIF}}$.
#
# **What this cell does.** 200 simulated studies with **no** real change. For
# each, tests the 6 co-regulated sets and 12 independent sets with the naive
# $z$ and the VIF-corrected $z$ (with $\bar\rho$ estimated within groups), and
# records the false positive rate at 0.05. **Output:** a figure.

# %%
def set_tests(E_):
    t_ = st.ttest_ind(E_[grp == 1], E_[grp == 0], axis=0).statistic; mu_, sd_ = t_.mean(), t_.std()
    out = []
    for s in sets:
        z = np.sqrt(m) * (t_[s].mean() - mu_) / sd_
        r_ = np.mean([mean_corr(E_[np.ix_(grp == g_, s)]) for g_ in (0, 1)])
        out.append((2 * st.norm.sf(abs(z)), 2 * st.norm.sf(abs(z) / np.sqrt(max(1.0, 1 + (m - 1) * r_)))))
    return np.array(out)
sims = np.array([set_tests(simulate(shift=False)) for _ in range(200)])   # 200 x 20 x 2
fpr = {lab: [np.mean(sims[:, sl, j] < 0.05) for j in (0, 1)] for lab, sl in [("co-regulated sets", slice(2, 8)), ("independent sets", slice(8, 20))]}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
xp = np.arange(2)
ax.bar(xp - 0.2, [fpr[k][0] for k in fpr], 0.4, color=COLORS["red"], label="naive competitive z")
ax.bar(xp + 0.2, [fpr[k][1] for k in fpr], 0.4, color=COLORS["blue"], label="VIF-corrected (29.5)")
ax.axhline(0.05, ls="--", color="black"); ax.set_xticks(xp, list(fpr)); ax.set_ylabel("false positive rate (no real change)")
ax.legend(fontsize=8); ax.set_title("Co-regulated sets fool the naive test")
show(fig, "vif_correction")

# %% [markdown]
# **What you see.** For co-regulated sets the naive test rejects far more than
# 5% of the time with nothing changed: their genes move together, so the set
# mean varies much more than independence predicts. The VIF correction brings
# the rate back towards 5%; for independent sets both are fine.
#

# %% [markdown]
# ### Example 3: How much does correlation inflate the set statistic?
#
# **Goal.** A set of $m = 100$ genes has mean inter-gene correlation
# 0.05. Compute the VIF (eq. (29.5)) and the inflation of the [test statistic](../../../docs/terms/test-statistic.md).

# %%
m2, rho2 = 100, 0.05
vif = 1 + (m2 - 1) * rho2
print(f"VIF = {vif:.2f};  z inflated {np.sqrt(vif):.2f}x")

# %% [markdown]
# **What you see.** VIF 5.95; statistic inflated 2.44-fold.
#
# **Why.** A tiny average correlation matters because it multiplies
# $m - 1$: the same design effect as in Module 01.
#

# %% [markdown]
# ## 4. The GSEA running-sum enrichment score
#
# Rank all genes by $t$. Walk down the list; step up at each set member (by
# $|r_j|^w/N_R$) and down at each non-member (by $1/(N - N_S)$). The
# enrichment score is the largest excursion (eq. (29.4)):
#
# $$\mathrm{ES} = \max_i\Big|\sum_{g_j\in S, j\le i}\frac{|r_j|^w}{N_R} - \sum_{g_j\notin S, j\le i}\frac{1}{N - N_S}\Big|,\qquad N_R = \sum_{g_j\in S}|r_j|^w$$
#
# where $r_j$ is the statistic of the gene at rank $j$, $N$ the number of
# genes, $N_S$ the set size and $w = 1$. Significance: permute sample labels.
#
# **What this cell does.** Draws the running sum for a changed set (1) and an
# independent null set (15), with sample-permutation p-values (200
# permutations). **Output:** a figure.

# %%
def running_sum(t_, s, w=1.0):
    order = np.argsort(-t_); ins = np.isin(order, s)
    up = np.where(ins, np.abs(t_[order]) ** w, 0.0); up /= up.sum()
    down = np.where(ins, 0.0, 1.0 / (len(t_) - len(s)))
    return np.cumsum(up - down)
def es(t_, s):
    rs = running_sum(t_, s); return rs[np.argmax(np.abs(rs))]
def perm_p(s, B=200):
    obs = es(tstat, s)
    null = [es(st.ttest_ind(E[q == 1], E[q == 0], axis=0).statistic, s) for q in (rng.permutation(grp) for _ in range(B))]
    return (1 + np.sum(np.abs(null) >= abs(obs))) / (B + 1)
fig, axs = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True)
for ax, k in zip(axs, (0, 14)):
    rs = running_sum(tstat, sets[k]); ax.plot(rs, color=COLORS["red"] if k == 0 else COLORS["grey"])
    pos = np.flatnonzero(np.isin(np.argsort(-tstat), sets[k]))
    ax.vlines(pos, -0.45, -0.38, color="black", lw=0.5); ax.axhline(0, color="black", lw=0.5)
    ax.set_title(f"set {k + 1}: ES = {es(tstat, sets[k]):.2f}, permutation p = {perm_p(sets[k]):.3f}"); ax.set_xlabel("gene rank (by t)")
axs[0].set_ylabel("running sum"); axs[0].set_ylim(-0.5, 0.8)
show(fig, "gsea_running_sum")

# %% [markdown]
# **What you see.** For the changed set, members cluster at the top of the
# ranking (ticks at the bottom) and the running sum climbs to a high peak; for
# the null set the members are spread out and the sum wanders near 0. Sample
# permutation keeps gene-gene correlation, so it gives a self-contained test
# (29.2) that is valid for co-regulated sets.
#

# %% [markdown]
# ### Example 4: The normalised score, the leading edge, and FDR below 0.25
#
# **Goal.** GSEA reports three more things per set. Compute them for all 20
# sets from the same 100 label permutations.
#
# - The **[normalised enrichment score](../../../docs/terms/normalised-enrichment-score.md)** divides ES by the mean of the set's
#   permutation ES values that have the same sign (eq. (29.6)), so sets with
#   different sizes and correlation become comparable.
# - The **FDR** compares each NES with the permutation NES of *all* sets
#   (eq. (29.7)): the share of permutation NES at least as large, divided by
#   the share of observed NES at least as large.
# - The **leading edge** is the set's genes ranked before the peak of the
#   running sum: the genes that drive the score.

# %%
B = 100
null_t = [st.ttest_ind(E[q == 1], E[q == 0], axis=0).statistic for q in (rng.permutation(grp) for _ in range(B))]
observed = np.array([es(tstat, s) for s in sets])
null_es = np.array([[es(t_, s) for s in sets] for t_ in null_t])            # permutations x sets
pos_scale = np.array([null_es[:, k][null_es[:, k] > 0].mean() for k in range(nsets)])
neg_scale = np.array([-null_es[:, k][null_es[:, k] < 0].mean() for k in range(nsets)])
normalise = lambda v: np.where(v >= 0, v / pos_scale, v / neg_scale)          # eq. (29.6)
nes, null_nes = normalise(observed), normalise(null_es)
def gsea_fdr(x):
    same = null_nes[null_nes >= 0] if x >= 0 else -null_nes[null_nes < 0]
    obs = nes[nes >= 0] if x >= 0 else -nes[nes < 0]
    return min(1.0, np.mean(same >= abs(x)) / np.mean(obs >= abs(x)))
table = pd.DataFrame({"set": np.arange(1, nsets + 1), "kind": kind, "ES": observed, "NES": nes,
                      "FDR": [gsea_fdr(x) for x in nes]}).sort_values("NES", ascending=False)
show_table(table.head(6), digits=3)
order_ = np.argsort(-tstat)
rs = running_sum(tstat, sets[0])
members = np.flatnonzero(np.isin(order_, sets[0]))                          # ranks of set-1 genes
leading = order_[members[members <= np.argmax(rs)]]
print(f"set 1 leading edge: {len(leading)} of 50 genes, {np.isin(leading, sets[0][:20]).sum()} of them among the 20 that shifted")

# %% [markdown]
# **What you see.** The two changed sets have the largest NES and an FDR
# near 0. A co-regulated null set has a raw ES almost as large, but its NES
# is much smaller: its permutation ES values are wide, because its genes
# move together, and eq. (29.6) divides by them. The best null sets reach FDR
# values between about 0.15 and 0.5, so one of them can pass the common
# "FDR below 0.25" rule. The leading edge of set 1 holds about half of its
# 50 genes, including most of the 20 that truly shifted.
#
# **Why.** Subramanian et al. (2005) suggested FDR below 25% because
# sample permutation with few samples has little power; it marks sets worth
# a closer look, and accepts that about one in four is a false lead. Report
# it as exploratory, not as a 5% claim, and list the leading-edge genes so
# readers can see what drives each set.


# %% [markdown]
# ## 5. Detectability bias
#
# **What this cell does.** Gives each gene a length; long genes have more
# reads and so less noise. Changes are placed at random, independent of
# length. Plots the fraction of truly changed genes detected by length decile,
# and the ORA p-value of a set made of the 50 longest genes. **Output:** a
# figure.

# %%
length = rng.lognormal(8, 0.8, G); sd_g = 1 / np.sqrt(length / np.median(length))   # longer gene, less noise
true_de = rng.uniform(size=G) < 0.1
E5 = rng.normal(0, 1, (n, G)) * sd_g + np.outer(grp, np.where(true_de, 0.8, 0.0))
t5 = st.ttest_ind(E5[grp == 1], E5[grp == 0], axis=0).statistic; sig5 = np.abs(t5) > 2.1
dec = np.digitize(length, np.quantile(length, np.linspace(0.1, 0.9, 9)))
det = [np.mean(sig5[true_de & (dec == d)]) for d in range(10)]
longest = np.argsort(-length)[:50]
p_long = st.hypergeom.sf(np.sum(sig5[longest]) - 1, G, 50, sig5.sum())
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(range(1, 11), det, "o-", color=COLORS["purple"])
ax.set_xlabel("gene length decile (short to long)"); ax.set_ylabel("fraction of true changes detected")
ax.set_title(f"Long genes are easier to detect; 'longest 50' set ORA p = {p_long:.1e}", fontsize=10)
show(fig, "detectability")
print(f"true change rate: longest-50 set {true_de[longest].mean():.2f}, all genes {true_de.mean():.2f}")

# %% [markdown]
# **What you see.** Power rises steeply with gene length, so a set of long
# genes collects more significant genes and can look "enriched" although its
# true change rate is the same as everyone else's. Tools such as `goseq`
# correct ORA for this.
#

# %% [markdown]
# ## What to take away
#
# 1. The universe for ORA is the tested, detectable genes.
# 2. Know which null you test: self-contained (permute samples) or competitive
#    (permute genes, with a correlation correction such as CAMERA).
# 3. Inter-gene correlation inflates naive set statistics by the VIF (29.5).
# 4. Prefer rank-based methods over thresholded lists; correct for
#    detectability; collapse redundant sets.
#
# **Next:** [Applied 30](30_networks_and_multiomics.ipynb).
