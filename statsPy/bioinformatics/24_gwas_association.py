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
# # Applied 24: Genome-wide association studies
#
# **Curriculum link:** Topic 24, equations (24.1)-(24.9)
# ([Topic 24](../../../docs/topics/topic-24-genotypes-gwas-and-statistical-genetics.md))
# **Core modules used:** 08 (many tests), 12 (regression), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 31 (honest prediction), 32 ([confounders](../../../docs/terms/confounder.md)).
#
# **Reading order:** step 53 of 72, about 90 minutes.
# **Next:** [Module 53 An EWAS, start to finish](53_ewas_start_to_finish.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 23 patients and controls differed in their mixture of blood cells, and hundreds of [CpGs](../../../docs/terms/cpg.md) looked like disease CpGs. The trap was a hidden third variable. In genetics there is a hidden third variable too: **ancestry**.
#
# Here is a real case. Campbell et al. (2005) compared tall and short people of European origin in the USA. A variant in the lactase gene, which helps adults to digest milk, was strongly associated with height ($p < 10^{-6}$). But this variant is frequent in some parts of Europe and
# rare in others, and height differs across Europe too. When people with the same origin were compared, most of the association was gone. The gene does not make people tall.
#
# A genome-wide association study (**[GWAS](../../../docs/terms/gwas.md)**) tests hundreds of thousands of variants or more. We simulate one, fall into this trap, and get out again.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [genotypes](../../../docs/terms/genotype.md) as numbers, and a check for errors, eq. (24.2) | [chi-square](../../../docs/terms/chi-square-distribution.md) by hand |
# | one regression per variant, eq. (24.1) | matrix products |
# | a threshold for a million tests, eq. (24.5); inflation, eq. (24.4) | QQ plot |
# | correcting for ancestry | `decompose.pca` |
# | why hits come in groups, eq. (24.6) | [correlation](../../../docs/terms/correlation.md) between variants |
# | scores for persons, eq. (24.8) | training and new people |
# | rare variants, eq. (24.7) | shuffling |


# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import decompose, plots              # course library

course.setup("24_gwas_association")
rng = np.random.default_rng(24)

# %% [markdown]
# ## 1. Genotypes
#
# At most places in the genome all people have the same letter. At a **[SNP](../../../docs/terms/snp.md)** there are two versions ([alleles](../../../docs/terms/allele.md)), say A and G. Everybody has two copies of the genome, so a person has 0, 1 or 2 copies of G. This number is the **genotype**. If the frequency of G is $p$ and people mix freely,
# we expect the Hardy-Weinberg shares:
#
# $$P(0) = (1-p)^2, \qquad P(1) = 2p(1-p), \qquad P(2) = p^2$$

# %% [markdown]
# ### Example 1: How many people have two copies?
#
# **Goal.** 1,000 people, and G has the frequency 0.3. How many people have 0, 1 and 2 copies?

# %%
p = 0.3
print([round(1000 * share) for share in ((1 - p) ** 2, 2 * p * (1 - p), p ** 2)])

# %% [markdown]
# **What you see.** 490, 420 and 90.
#
# Now our study: 2,000 people, 1,000 from each of two ancestry groups, and 3,000 SNPs. The allele frequencies differ a little between the groups. SNPs that are close to each other are inherited together. So neighbours are correlated, which is called **[linkage disequilibrium](../../../docs/terms/linkage-disequilibrium.md)** (LD). We
# simulate it in blocks of 10 SNPs.

# %%
people, snps, block = 2000, 3000, 10
ancestry = np.repeat([0, 1], people // 2)
frequency = np.clip(rng.uniform(0.1, 0.9, snps) + rng.normal(0, 0.08, (2, snps)), 0.03, 0.97)      # one row per group

def one_copy():                                                                                  # one copy of the genome for each person
    z = rng.normal(size=(people, snps // block, block))
    for k in range(1, block):
        z[:, :, k] = 0.9 * z[:, :, k - 1] + np.sqrt(1 - 0.81) * z[:, :, k]                       # like the neighbour in the same block
    return (stats.norm.cdf(z.reshape(people, snps)) < frequency[ancestry]).astype(int)

genotype = one_copy() + one_copy()                                                               # 0, 1 or 2

fig, ax = plt.subplots(figsize=(6, 4.6))
plots.heatmap(ax, np.corrcoef(genotype[:, :40].T) ** 2, cmap="Reds", vmin=0, vmax=1, colorbar_label="r squared", title="40 neighbouring SNPs")
course.show(fig, "ld_blocks")

# %% [markdown]
# **What you see.** Blocks along the diagonal. Inside a block, one SNP tells you a lot about its neighbours. This will matter in section 5.

# %% [markdown]
# ### Example 2: LD by hand
#
# **Goal.** Allele A has frequency 0.6 and allele B, at a SNP nearby, 0.3. On 25% of all chromosomes both occur together. How strong is the LD (eq. (24.6))?
#
# $$D = p_{AB} - p_A\,p_B, \qquad r^2 = \frac{D^2}{p_A(1-p_A)\,p_B(1-p_B)}$$

# %%
p_a, p_b, p_ab = 0.6, 0.3, 0.25
d = p_ab - p_a * p_b
print(f"D = {d:.2f}, r squared = {d ** 2 / (p_a * (1 - p_a) * p_b * (1 - p_b)):.3f}")

# %% [markdown]
# **What you see.** $D = 0.07$: together more often than by chance, which would be $0.6\times0.3 = 0.18$. But $r^2 = 0.097$ is low. One SNP is a poor replacement for the other.

# %% [markdown]
# ## 2. First clean the data
#
# The machine makes errors. A typical one: some people with genotype 1 are read as 0. Then there are too few 1s, and the Hardy-Weinberg shares do not fit. We test this with a chi-square statistic (eq. (24.2)):
#
# $$X^2 = \sum_{k=0}^{2} \frac{(O_k - E_k)^2}{E_k} \sim \chi^2_1$$
#
# where $O_k$ is the observed number of people with genotype $k$ and $E_k$ the expected number. We spoil 15 SNPs and see if the test finds them.

# %%
spoiled = rng.choice(snps, 15, replace=False)
for j in spoiled:
    ones = np.flatnonzero(genotype[:, j] == 1)
    genotype[rng.choice(ones, int(0.3 * len(ones)), replace=False), j] = 0                       # 30% of the 1s are read as 0

def hardy_weinberg_p(g):
    observed = np.array([(g == k).sum(axis=0) for k in range(3)])
    p = g.mean(axis=0) / 2
    expected = len(g) * np.array([(1 - p) ** 2, 2 * p * (1 - p), p ** 2])
    return stats.chi2.sf(np.sum((observed - expected) ** 2 / expected, axis=0), 1)

def qq_plot(ax, p, title, marked=None):
    order = np.argsort(p)
    expected = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
    colours = np.full(len(p), plots.PALETTE["grey"]) if marked is None else np.where(np.isin(order, marked), plots.PALETTE["red"], plots.PALETTE["grey"])
    ax.scatter(expected, -np.log10(p[order]), s=8, c=colours)
    ax.plot([0, expected.max()], [0, expected.max()], color="black", ls="--")
    ax.set_xlabel("expected -log10(p)")
    ax.set_ylabel("observed -log10(p)")
    ax.set_title(title)

within = np.minimum(hardy_weinberg_p(genotype[ancestry == 0]), hardy_weinberg_p(genotype[ancestry == 1]))
together = hardy_weinberg_p(genotype)
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
qq_plot(axes[0], hardy_weinberg_p(genotype[ancestry == 0]), "one ancestry group", spoiled)
qq_plot(axes[1], together, "both groups together", spoiled)
course.show(fig, "hardy_weinberg")

good = within > 1e-6
print(f"removed {np.sum(~good)} SNPs, {np.sum(~good[spoiled])} of them spoiled")
print(f"good SNPs with p < 0.01, one group: {np.mean(np.delete(hardy_weinberg_p(genotype[ancestry == 0]), spoiled) < 0.01):.1%}, together: {np.mean(np.delete(together, spoiled) < 0.01):.1%}")

# %% [markdown]
# **What you see.** Left: the spoiled SNPs (red) stand out, and all others follow the diagonal. Right: with both groups together also good SNPs move away from the line.
#
# **Why.** Mix two groups with different allele frequencies, and there are fewer people with genotype 1 than expected, without any error. So test within one ancestry group. In a study of patients and controls, test in the controls, because a real effect can also change the shares in
# patients. For real data use the exact test; the chi-square version gives too many false alarms for rare alleles (Wigginton et al. 2005). Anderson et al. (2010) describe the other checks: missing values, sex, relatives, sample swaps.

# %% [markdown]
# ## 3. The first scan
#
# Now the trait, for example height in standard units. Three SNPs have a clear effect of 0.35 per copy, 60 others a tiny one. And there is one more difference, which has nothing to do with genes: the second group is 0.8 higher, for example because of a different diet.
#
# For each SNP we fit the additive model (eq. (24.1)):
#
# $$\mathbb{E}[y_i] = \beta_0 + \beta_g\, g_i + \mathbf{z}_i^\top\boldsymbol{\gamma}$$
#
# where $y_i$ is the trait of person $i$, $g_i$ the genotype, $\beta_g$ the effect per copy, and $\mathbf{z}_i$ other variables. In the first scan there are none.
#
# **Which threshold?** With a million tests, 5% false alarms would be 50,000 hits. Pe'er et al. (2008) estimated that the common variants in Europeans are worth about one million independent tests. [Bonferroni](../../../docs/terms/bonferroni-correction.md) gives (eq. (24.5)):
#
# $$\frac{0.05}{1{,}000{,}000} = 5\times10^{-8}$$
#
# They found about twice as many independent tests in African populations. So the threshold is not a law of nature.

# %%
causal = np.array([505, 1505, 2505])
tiny = rng.choice(np.setdiff1d(np.arange(snps), np.concatenate([np.arange(c - 5, c + 5) for c in causal])), 60, replace=False)
effect = np.zeros(snps)
effect[causal], effect[tiny] = 0.35, rng.normal(0, 0.05, 60)
trait = (genotype - genotype.mean(axis=0)) @ effect + 0.8 * ancestry + rng.normal(0, 1, people)

def scan(g, y, z=None):
    """One regression per SNP; z holds other variables. Works with the residuals after z (Module 12)."""
    columns = np.ones((len(y), 1)) if z is None else np.column_stack([np.ones(len(y)), z])
    q, _ = np.linalg.qr(columns)
    g, y = g - q @ (q.T @ g), y - q @ (q.T @ y)
    size = np.sum(g ** 2, axis=0)
    beta = g.T @ y / size
    df = len(y) - columns.shape[1] - 1
    t = beta / np.sqrt((y @ y - beta ** 2 * size) / df / size)
    return pd.DataFrame({"effect": beta, "t": t, "p": 2 * stats.t.sf(np.abs(t), df)})

position = np.flatnonzero(good)
near_causal = np.isin(position // block, np.concatenate([causal, tiny]) // block)                 # in the block of a SNP with an effect
g = genotype[:, good].astype(float)

def manhattan(ax, p, title):
    ax.scatter(position, -np.log10(p), s=6, color=np.where((position // 500) % 2 == 0, plots.PALETTE["blue"], plots.PALETTE["grey"]))
    ax.axhline(-np.log10(5e-8), color=plots.PALETTE["red"], ls="--")
    ax.scatter(causal, np.full(3, -1), marker="^", s=50, color=plots.PALETTE["orange"])
    ax.set_xlabel("position of the SNP (orange: the three clear effects)")
    ax.set_ylabel("-log10(p)")
    ax.set_title(title)

def report(result, name):
    hits = result.p.to_numpy() < 5e-8
    print(f"{name}: {hits.sum()} hits, {np.sum(hits & ~near_causal)} of them in blocks without any effect")
    print(f"    lambda = {np.median(result.t ** 2) / 0.4549:.2f}")

first = scan(g, trait)
report(first, "first scan")
fig, axes = plt.subplots(1, 2, figsize=(14, 4), width_ratios=[2, 1])
manhattan(axes[0], first.p.to_numpy(), "First scan")
qq_plot(axes[1], first.p.to_numpy(), "QQ plot")
course.show(fig, "first_scan")

# %% [markdown]
# **What you see.** Hits all over the genome. Most lie in blocks where no SNP has any effect. The QQ plot leaves the diagonal right at the beginning. With a few real effects, only the last points on the right should leave it.
#
# One number for this is the **genomic inflation factor** (eq. (24.4)), an idea of Devlin and Roeder (1999):
#
# $$\lambda = \frac{\text{median of the observed } t^2}{0.4549}$$
#
# 0.4549 is the median of the chi-square distribution with 1 degree of freedom, the value we expect if nothing happens. So $\lambda$ should be near 1.

# %% [markdown]
# ## 4. Correct for ancestry
#
# Why does this happen? The second group is higher because of its diet. A SNP that is more frequent in the second group is then more frequent in tall people. Ancestry is a confounder (Module 32). But we usually do not know the diet, and people do not know their exact ancestry.
#
# The genotypes themselves know it. Price et al. (2006) computed the principal components of all SNPs (Module 17) and put the first ones into the model. Neighbouring SNPs say almost the same, so every third SNP is enough. We take 10 components.

# %%
components = decompose.pca(g[:, ::3], scale=True)["scores"][:, :10]
second = scan(g, trait, components)
report(second, "with 10 components")
report(scan(g, trait, ancestry), "with the true ancestry (known only in a simulation)")

fig, axes = plt.subplots(1, 3, figsize=(17, 4), width_ratios=[1, 2, 1])
axes[0].scatter(components[:, 0], components[:, 1], s=5, color=np.where(ancestry == 1, plots.PALETTE["red"], plots.PALETTE["blue"]))
axes[0].set_xlabel("PC1")
axes[0].set_ylabel("PC2")
axes[0].set_title("Every point is a person")
manhattan(axes[1], second.p.to_numpy(), "Second scan, with 10 components")
qq_plot(axes[2], second.p.to_numpy(), "QQ plot")
course.show(fig, "second_scan")

# %% [markdown]
# **What you see.** The first component separates the two groups, although nobody told the program about them. In the second scan the false towers are gone, and the three true ones are left. $\lambda$ falls to a value a little above 1.
#
# Is the rest still ancestry? No. With the true ancestry in the model $\lambda$ is about the same. The rest comes from the 60 tiny effects, which are real, and from chance, because our genome is so small. In large studies many small effects raise $\lambda$ without any error (Yang et al. 2011). LD score regression tells the two reasons apart
# (Bulik-Sullivan et al. 2015; Module 43).
#
# Relatives in the study need more than components: a [mixed model](../../../docs/terms/mixed-model.md) in which related people have correlated [random effects](../../../docs/terms/fixed-and-random-effects.md) (eq. (24.3)).

# %% [markdown]
# ### Example 3: Inflation by hand
#
# **Goal.** A study reports a median $t^2$ of 0.52. How large is $\lambda$?

# %%
print(f"lambda = {0.52 / stats.chi2.ppf(0.5, 1):.2f}")

# %% [markdown]
# **What you see.** 1.14. The authors should explain where this comes from.

# %% [markdown]
# ## 5. Hits come in groups
#
# We look closely at one of the towers. Each point is a SNP. The colour shows the LD with the best SNP.

# %%
p_second = second.p.to_numpy()
window = np.flatnonzero(np.abs(position - 1505) <= 30)
best = window[np.argmin(p_second[window])]
ld = np.array([np.corrcoef(g[:, best], g[:, j])[0, 1] ** 2 for j in window])

fig, ax = plt.subplots(figsize=(9, 4))
points = ax.scatter(position[window], -np.log10(p_second[window]), c=ld, cmap="viridis_r", vmin=0, vmax=1, s=45)
fig.colorbar(points, ax=ax, label="r squared with the best SNP")
ax.axvline(1505, color=plots.PALETTE["orange"], ls=":", lw=2, label="the SNP with the effect")
ax.axhline(-np.log10(5e-8), color=plots.PALETTE["red"], ls="--")
ax.set_xlabel("position of the SNP")
ax.set_ylabel("-log10(p)")
ax.legend()
course.show(fig, "one_tower")

def clump(p, limit=5e-8, r2=0.1):
    waiting, leads = [j for j in np.argsort(p) if p[j] < limit], []
    while waiting:
        lead = waiting.pop(0)
        leads.append(lead)
        waiting = [j for j in waiting if np.corrcoef(g[:, lead], g[:, j])[0, 1] ** 2 <= r2]
    return leads

print(f"{np.sum(p_second < 5e-8)} hits, {len(clump(p_second))} independent signals at {sorted(int(position[j]) for j in clump(p_second))}")

# %% [markdown]
# **What you see.** Only one SNP has an effect, but its neighbours are significant too, because they travel with it. **Clumping** takes the best SNP, removes all SNPs in LD with it, and goes on with the next one. So many hits become a few signals. If one tower leaves two signals, test the second SNP again with the first one in the model.
#
# The best SNP is not always the true one. By chance a neighbour can win. [Fine-mapping](../../../docs/terms/fine-mapping-and-credible-set.md) asks which SNPs of a tower could be the cause (Schaid et al. 2018; Module 43).

# %% [markdown]
# ## 6. A score for each person
#
# A **[polygenic score](../../../docs/terms/polygenic-score.md)** adds up the effects over many SNPs (eq. (24.8)):
#
# $$\text{score}_i = \sum_j \hat\beta_j\, g_{ij}$$
#
# where $\hat\beta_j$ is the estimated effect of SNP $j$. How well does it predict the trait? We take SNPs with $p < 10^{-4}$ and measure $R^2$ (the squared correlation with the trait, after the components). There are three ways to do it, and two are wrong. We repeat each one for 20 random splits of the people.

# %%
q, _ = np.linalg.qr(np.column_stack([np.ones(people), components]))
g_clean, trait_clean = g - q @ (q.T @ g), trait - q @ (q.T @ trait)

def score_r2(train, test):
    result = scan(g_clean[train], trait_clean[train])
    chosen = result.p.to_numpy() < 1e-4
    score = g_clean[test][:, chosen] @ result.effect.to_numpy()[chosen]
    return np.corrcoef(score, trait_clean[test])[0, 1] ** 2

rows = []
for _ in range(20):
    half = rng.permutation(people) < people // 2
    rows.append([score_r2(half, half), score_r2(np.full(people, True), ~half), score_r2(half, ~half)])
r2 = pd.DataFrame({"R squared": np.mean(rows, axis=0)}, index=["same people", "GWAS included the test people", "new people"])
course.show_table(r2, digits=3)

fig, ax = plt.subplots(figsize=(8, 2.8))
ax.barh(r2.index, r2["R squared"], color=[plots.PALETTE[c] for c in ("red", "orange", "blue")])
ax.invert_yaxis()
ax.set_xlabel("R squared of the score")
course.show(fig, "polygenic_score")

# %% [markdown]
# **What you see.** The score looks best in the people it was made from. If the test people were a part of the GWAS, the result is too good as well. Only new people give the honest number. This is the [leakage](../../../docs/terms/data-leakage.md) of Module 31, and Wray et al. (2013) describe it as a common mistake with polygenic scores.
#
# A second limit: a score works best in people with the same ancestry as in the GWAS. Martin et al. (2019) report that the scores available at that time were several times more accurate in people of European ancestry than in others, because most studies were done there.

# %% [markdown]
# ## 7. Rare variants
#
# Some variants are so rare that only a few people of 2,000 have them. One by one we have no chance to find their effect. So we test all rare variants of a gene together. There are two ideas:
#
# - **Burden test:** count the rare variants of each person and use this number in a regression. Good if all of them push in the same direction.
# - **SKAT** (Wu et al. 2011): for each variant $j$ compute the score $S_j = \sum_i g_{ij}(y_i - \hat\mu_i)$, where $\hat\mu_i$ is the prediction without the gene. Then add up the squares (eq. (24.7)): $Q = \sum_j w_j S_j^2$, with weights $w_j$. Squares cannot cancel.

# %% [markdown]
# ### Example 4: Which test for which gene?
#
# **Goal.** A gene has 10 rare variants with frequency 0.3%. In the first case all of them raise the trait. In the second case half of them raise it and half lower it. How often does each test find the gene? We get the [p-values](../../../docs/terms/p-value.md) by shuffling the trait, and take $w_j = 1$.

# %%
def gene_tests(effects, shuffles=200):
    rare = rng.binomial(2, 0.003, (people, 10)).astype(float)
    y = rare @ effects + rng.normal(0, 1, people)
    shuffled = np.column_stack([y] + [rng.permutation(y) for _ in range(shuffles)])               # the first column is the real one
    scores = (rare - rare.mean(axis=0)).T @ shuffled                                              # one S for each variant and column
    statistics = {"burden": np.sum(scores, axis=0) ** 2, "SKAT": np.sum(scores ** 2, axis=0)}
    return [np.mean(value >= value[0]) for value in statistics.values()]

signs = {"no effect": np.zeros(10), "all raise the trait": np.full(10, 0.4), "half raise, half lower": np.repeat([0.7, -0.7], 5)}
rare_table = pd.DataFrame({name: np.mean([np.array(gene_tests(e)) < 0.05 for _ in range(200)], axis=0) for name, e in signs.items()}, index=["burden", "SKAT"]).T
course.show_table(rare_table, digits=2)

fig, ax = plt.subplots(figsize=(8, 3.2))
for i, (name, colour) in enumerate([("burden", "orange"), ("SKAT", "blue")]):
    ax.barh(np.arange(3) + 0.4 * i - 0.2, rare_table[name], 0.4, color=plots.PALETTE[colour], label=name)
ax.axvline(0.05, color="black", ls="--")
ax.set_yticks(range(3), rare_table.index)
ax.invert_yaxis()
ax.set_xlim(0, 1.3)
ax.set_xlabel("share of studies with p < 0.05")
ax.legend(loc="upper right")
course.show(fig, "rare_variants")

# %% [markdown]
# **What you see.** Without an effect both tests stay near 5%. If all variants raise the trait, the burden test is better. If the directions are mixed, the effects cancel in the burden test, and it sees almost nothing. SKAT still works.

# %% [markdown]
# ## 8. What to do when
#
# | Situation | Do this |
# |---|---|
# | raw genotypes | remove SNPs and people with many missing values, SNPs that fail Hardy-Weinberg within one group, sample swaps (Anderson et al. 2010; Marees et al. 2018 give a tutorial with scripts) |
# | people from different places | components of the genotypes in the model; look at $\lambda$ and the QQ plot |
# | relatives | mixed model |
# | common variants | threshold $5\times10^{-8}$ |
# | many hits in one place | clump, then fine-map before you name a gene |
# | rare variants | tests per gene |
# | a polygenic score | test it in new people, and report the ancestry of both groups |
# | "does X cause Y?" | variants as natural experiments ([Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md)), Module 56 |

# %% [markdown]
# ### Example 5: From variants to a cause
#
# **Goal.** Three independent SNPs change the cholesterol level by 0.10, 0.20 and 0.15. The same SNPs change a disease score by 0.05, 0.09 and 0.08, each with [standard error](../../../docs/terms/standard-error.md) 0.02. How much does cholesterol change the score? The usual estimate weights the SNPs by their precision (eq. (24.9); Burgess et al. 2013):
#
# $$\hat\beta = \frac{\sum_j \hat\beta_{Xj}\,\hat\beta_{Yj}/\sigma_{Yj}^2}{\sum_j \hat\beta_{Xj}^2/\sigma_{Yj}^2}$$

# %%
on_x, on_y = np.array([0.10, 0.20, 0.15]), np.array([0.05, 0.09, 0.08])
print(f"estimate {np.sum(on_x * on_y / 0.02 ** 2) / np.sum(on_x ** 2 / 0.02 ** 2):.2f}")

# %% [markdown]
# **What you see.** About 0.48 per unit.
#
# **Why it can fail.** The estimate is right only if the SNPs act on the disease *through* cholesterol and in no other way. The data cannot prove this. Bowden et al. (2015) give a check (MR-Egger) that can discover some violations.

# %% [markdown]
# ## What to take away
#
# 1. A genotype is a number: 0, 1 or 2.
# 2. Check for errors first. Hardy-Weinberg within one ancestry group finds many of them.
# 3. Ancestry is the great confounder. Principal components of the genotypes remove it.
# 4. $5\times10^{-8}$ is Bonferroni for a million independent tests.
# 5. A tower of hits is usually one signal. The best SNP need not be the cause.
# 6. Test a score in new people.
#
# ## Sources
#
# - Anderson CA, et al. (2010). Data quality control in genetic case-control association studies. *Nature Protocols* 5(9):1564-1573. [doi](https://doi.org/10.1038/nprot.2010.116)
# - Bowden J, Davey Smith G, Burgess S (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *International Journal of Epidemiology* 44(2):512-525. [doi](https://doi.org/10.1093/ije/dyv080)
# - Bulik-Sullivan BK, et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics* 47(3):291-295. [doi](https://doi.org/10.1038/ng.3211)
# - Burgess S, Butterworth A, Thompson SG (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. *Genetic Epidemiology* 37(7):658-665. [doi](https://doi.org/10.1002/gepi.21758)
# - Campbell CD, et al. (2005). Demonstrating stratification in a European American population. *Nature Genetics* 37(8):868-872. [doi](https://doi.org/10.1038/ng1607)
# - Devlin B, Roeder K (1999). Genomic control for association studies. *Biometrics* 55(4):997-1004. [doi](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
# - Marees AT, et al. (2018). A tutorial on conducting genome-wide association studies: quality control and statistical analysis. *International Journal of Methods in Psychiatric Research* 27(2):e1608. [doi](https://doi.org/10.1002/mpr.1608)
# - Martin AR, et al. (2019). Clinical use of current polygenic risk scores may exacerbate health disparities. *Nature Genetics* 51(4):584-591. [doi](https://doi.org/10.1038/s41588-019-0379-x)
# - Pe'er I, Yelensky R, Altshuler D, Daly MJ (2008). Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genetic Epidemiology* 32(4):381-385. [doi](https://doi.org/10.1002/gepi.20303)
# - Price AL, et al. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nature Genetics* 38(8):904-909. [doi](https://doi.org/10.1038/ng1847)
# - Schaid DJ, Chen W, Larson NB (2018). From genome-wide associations to candidate causal variants by statistical fine-mapping. *Nature Reviews Genetics* 19(8):491-504. [doi](https://doi.org/10.1038/s41576-018-0016-z)
# - Wigginton JE, Cutler DJ, Abecasis GR (2005). A note on exact tests of Hardy-Weinberg equilibrium. *American Journal of Human Genetics* 76(5):887-893. [doi](https://doi.org/10.1086/429864)
# - Wray NR, et al. (2013). Pitfalls of predicting complex traits from SNPs. *Nature Reviews Genetics* 14(7):507-515. [doi](https://doi.org/10.1038/nrg3457)
# - Wu MC, et al. (2011). Rare-variant association testing for sequencing data with the sequence kernel association test. *American Journal of Human Genetics* 89(1):82-93. [doi](https://doi.org/10.1016/j.ajhg.2011.05.029)
# - Yang J, et al. (2011). Genomic inflation factors under polygenic inheritance. *European Journal of Human Genetics* 19(7):807-812. [doi](https://doi.org/10.1038/ejhg.2011.39)
#
# **Next:** [Module 53 An EWAS, start to finish](53_ewas_start_to_finish.ipynb).
