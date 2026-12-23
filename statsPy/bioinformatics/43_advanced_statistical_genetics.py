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
# # Applied 43: Which variant, which gene, how large?
#
# **Curriculum link:** Topic 43, equations (43.1)-(43.8)
# ([Topic 43](../../../docs/topics/topic-43-fine-mapping-colocalisation-and-heritability.md))
# **Core modules used:** 08 (selection), 11 (regression), 24 ([GWAS](../../../docs/terms/gwas.md)), 32 (natural experiments), 33 ([Bayes factors](../../../docs/terms/bayes-factor.md)).
#
# **Reading order:** step 69 of 74, about 90 minutes.
# **Next:** [Module 56 Instruments, mediation and heritability](56_instruments_mediation_heritability.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 24 we scanned the genome and found towers of significant [SNPs](../../../docs/terms/snp.md). A tower is a place on the genome. It does not tell us which SNP is the cause, or which gene.
#
# **A real case.** The strongest signal for obesity lies inside of the gene *FTO*. So is *FTO* the obesity gene? Smemo et al. (2014) found that this piece of DNA touches the start of another gene, *IRX3*, far away. In human brains the obesity SNPs go together with the expression of *IRX3*, not of *FTO*. Claussnitzer et al. (2015) then found one SNP in the region that changes a switch for *IRX3* and *IRX5* in fat cells. The nearest gene was not the answer.
#
# This module takes the steps after a GWAS, with one question each:
#
# 1. Which SNP of the tower could be the cause?
# 2. Do the disease and the gene share the same SNP?
# 3. Are thousands of weak signals real, or a [bias](../../../docs/terms/bias.md)?
# 4. Does one trait cause another, if some SNPs break the rules?
# 5. How large is the effect really?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [fine-mapping](../../../docs/terms/fine-mapping-and-credible-set.md): a list of possible causes, eqs. (43.1)-(43.3) | Bayes factors for many SNPs at once |
# | [colocalisation](../../../docs/terms/colocalisation.md), eq. (43.4) | adding very small numbers on the log scale |
# | [LD](../../../docs/terms/linkage-disequilibrium.md) score regression, eqs. (43.5)-(43.6) | regression with `np.polyfit` |
# | [Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md) with bad SNPs, eq. (43.7) | weighted median |
# | the winner's curse, eq. (43.8) | selection of the largest results |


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
from biostat import plots                # course library

course.setup("43_advanced_statistical_genetics")
rng = np.random.default_rng(43)

# %% [markdown]
# ## 1. Which SNP is the cause?
#
# We make 60 SNPs that lie next to each other, in 4000 people. Neighbours are in strong LD: they are inherited together. Only SNP 30 changes the trait.

# %%
def genotypes(people, snps, rho, shift=0):
    """0, 1 or 2 copies of each SNP. `rho` links the neighbours, `shift` makes copies rarer in a population."""
    copies = 0
    for parent in range(2):
        z = rng.normal(size=(people, snps))
        for j in range(1, snps):
            z[:, j] = rho * z[:, j - 1] + np.sqrt(1 - rho ** 2) * z[:, j]
        copies = copies + (z > 0.3 + shift)
    return copies.astype(float)

def scan(g, traits):
    """Effect and standard error of each SNP (rows) for each trait (columns), one simple regression each."""
    g, traits = g - g.mean(axis=0), traits - traits.mean(axis=0)
    spread = np.sum(g ** 2, axis=0)[:, None]
    effect = g.T @ traits / spread
    rest = np.sum(traits ** 2, axis=0) - effect ** 2 * spread
    return effect, np.sqrt(rest / (len(g) - 2) / spread)

people, snps, cause = 4000, 60, 29                                                      # SNP 30 has index 29
g = genotypes(people, snps, 0.99)
trait = 0.2 * g[:, [cause]] + rng.normal(size=(people, 1))
effect, se = scan(g, trait)
minus_log_p = -np.log10(2 * stats.norm.sf(np.abs(effect / se)))[:, 0]
print(f"best SNP: {np.argmax(minus_log_p) + 1}, SNPs below p = 5e-8: {np.sum(minus_log_p > -np.log10(5e-8))}")

# %% [markdown]
# For each SNP we ask: how much better do the data fit if this SNP has an effect? That is a Bayes factor (Module 33). Wakefield (2009) gives a simple form that needs only the estimate and its [standard error](../../../docs/terms/standard-error.md) (eq. (43.1)):
#
# $$\text{ABF} = \sqrt{\frac{s^2}{s^2+W}}\;\exp\!\Big(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\Big)$$
#
# where $\hat\beta$ is the estimated effect, $s$ its standard error, and $W$ says how large real effects usually are (their [variance](../../../docs/terms/variance.md); here $0.15^2$).
#
# Assume that exactly one SNP of the tower is the cause, and each has the same chance before we look. Then the probability of SNP $j$ is its share of the total (eq. (43.2)):
#
# $$\text{PIP}_j = \frac{\text{ABF}_j}{\sum_k \text{ABF}_k}$$
#
# PIP means [posterior](../../../docs/terms/prior-and-posterior.md) inclusion probability. Sort the SNPs by PIP and take them until the sum is at least 0.95 (eq. (43.3)). This list is the **95% credible set**.

# %%
def log_abf(effect, se, w=0.15 ** 2):
    return 0.5 * np.log(se ** 2 / (se ** 2 + w)) + w / (se ** 2 + w) * effect ** 2 / (2 * se ** 2)

def probabilities(log_bayes):
    shares = np.exp(log_bayes - log_bayes.max(axis=0))                                  # the largest one becomes 1: no overflow
    return shares / shares.sum(axis=0)

def credible_set(pip, level=0.95):
    """True for the SNPs in the set: a SNP is needed as long as the better ones do not reach the level."""
    order = np.argsort(-pip, axis=0)
    ordered = np.take_along_axis(pip, order, axis=0)
    needed = np.cumsum(ordered, axis=0) - ordered < level - 1e-9
    inside = np.zeros(pip.shape, dtype=bool)
    np.put_along_axis(inside, order, needed, axis=0)
    return inside

pip = probabilities(log_abf(effect, se))
inside = credible_set(pip)[:, 0]
number = np.arange(1, snps + 1)
fig, axes = plt.subplots(1, 2, figsize=(13, 4))
points = axes[0].scatter(number, minus_log_p, c=np.corrcoef(g.T)[cause] ** 2, cmap="viridis_r", vmin=0, vmax=1, s=35)
fig.colorbar(points, ax=axes[0], label="r squared with SNP 30")
axes[0].axhline(-np.log10(5e-8), color=plots.PALETTE["red"], ls="--")
axes[0].set(xlabel="SNP", ylabel="-log10(p)", title="the tower")
axes[1].bar(number, pip[:, 0], color=np.where(inside, plots.PALETTE["red"], plots.PALETTE["grey"]))
axes[1].set(xlabel="SNP", ylabel="PIP", title=f"size of the credible set (red): {inside.sum()}")
for ax in axes:
    ax.axvline(cause + 1, color="black", ls=":")
course.show(fig, "fine_mapping")

# %% [markdown]
# **What you see.** Many neighbours are significant, but only a few can be the cause. The dotted line marks the true one. The set is a small list to test in the laboratory. Maller et al. (2012) did this for 14 regions and 3 diseases. In 3 of the regions much of the probability was on a single SNP.
#
# ### Example 1: A Bayes factor by hand
#
# **Goal.** A SNP has effect 0.1 with standard error 0.02. How strong is the evidence?

# %%
print(f"Bayes factor {np.exp(log_abf(0.1, 0.02)):,.0f}")

# %% [markdown]
# **What you see.** The data are about 28,000 times more probable with an effect than without.
#
# **Why.** $z = 0.1/0.02 = 5$. The exponential part gives $e^{0.98 \times 12.5}$, about 216,000. The square root (0.13) takes some of it back, because "some effect" is a vague guess.
#
# ### Example 2: A credible set by hand
#
# **Goal.** The PIPs are 0.5, 0.3, 0.1, 0.05 and 0.05. How many SNPs are in the 95% set?

# %%
print(credible_set(np.array([[0.5, 0.3, 0.1, 0.05, 0.05]]).T).sum())

# %% [markdown]
# **What you see.** Four: 0.5 + 0.3 + 0.1 + 0.05 = 0.95.
#
# Can we trust the set? We repeat the study 1000 times with a weaker effect (0.15), each time with another cause. Then we break the assumption: two SNPs are causes.

# %%
repeats = 1000
def fine_map(causes):
    """`causes`: one row for each cause, one column for each study."""
    traits = rng.normal(size=(people, repeats)) + 0.15 * sum(g[:, row] for row in causes)
    effect, se = scan(g, traits)
    inside = credible_set(probabilities(log_abf(effect, se)))
    return np.argmax(np.abs(effect / se), axis=0), inside, [inside[row, np.arange(repeats)] for row in causes]

one = rng.integers(0, snps, repeats)
best, inside, (found,) = fine_map([one])
print(f"one cause:  the best SNP is the cause in {np.mean(best == one):.0%}, the set contains it in {np.mean(found):.0%}, typical size {np.median(inside.sum(axis=0)):.0f} SNPs")
_, _, (first, second) = fine_map([np.full(repeats, 14), np.full(repeats, 44)])
print(f"two causes: the set contains both in {np.mean(first & second):.0%}")

# %% [markdown]
# **What you see.** The best SNP is the wrong one in about one of four studies. The credible set contains the cause in 98 to 99% of the studies, as promised, and it is short: typically 3 SNPs of 60. With two causes the promise is broken. Only one set in five contains both, and nothing in the result warns us.
#
# **Why.** The method was told that there is one cause, so it picks one of the two towers. Newer methods allow several causes: FINEMAP (Benner et al. 2016) and SuSiE (Wang et al. 2020), which gives one set for each cause. All of them need the LD of the *same* kind of people as in the GWAS. Schaid et al. (2018) review the choices.

# %% [markdown]
# ## 2. Which gene? Two towers in the same place
#
# A SNP can also change the expression of a gene (an **eQTL**). If the tower of the disease and the tower of the gene are in the same place, is it the same SNP? Or two different SNPs that are neighbours? This was the question for *FTO* and *IRX3*.
#
# **Colocalisation** (Giambartolomei et al. 2014) compares five stories:
#
# | | the story | weight |
# |---|---|---|
# | $H_0$ | no cause here | 1 |
# | $H_1$ | only the disease | $p_1 \sum_j A_j$ |
# | $H_2$ | only the gene | $p_2 \sum_j B_j$ |
# | $H_3$ | both, two different SNPs | $p_1 p_2 \sum_{j \ne k} A_j B_k$ |
# | $H_4$ | both, the **same** SNP | $p_{12} \sum_j A_j B_j$ |
#
# where $A_j$ and $B_j$ are the Bayes factors of SNP $j$ for the disease and for the gene, $p_1 = p_2 = 10^{-4}$ are the chances that a SNP acts on one trait, and $p_{12} = 10^{-5}$ on both. Divide each weight by the sum, and you have the probability of each story. The last row is eq. (43.4).

# %%
def log_sum(x):
    """log of the sum of exp(x), without overflow."""
    top = x.max(axis=0)
    return top + np.log(np.sum(np.exp(x - top), axis=0))

def colocalise(a, b, p1=1e-4, p2=1e-4, p12=1e-5):
    """Probability of the five stories from the log Bayes factors of two traits."""
    sum_a, sum_b, same = log_sum(a), log_sum(b), log_sum(a + b)
    different = sum_a + sum_b + np.log1p(-np.exp(same - sum_a - sum_b))
    return probabilities(np.array([0 * sum_a, np.log(p1) + sum_a, np.log(p2) + sum_b, np.log(p1 * p2) + different, np.log(p12) + same]))

def average_stories(gene_snp, gene_people=people, repeats=300):
    """The disease comes from SNP 30, the gene from `gene_snp`; the gene is measured in fewer people."""
    disease = 0.15 * g[:, [cause]] + rng.normal(size=(people, repeats))
    gene = 0.2 * g[:gene_people, [gene_snp]] + rng.normal(size=(gene_people, repeats))
    return colocalise(log_abf(*scan(g, disease)), log_abf(*scan(g[:gene_people], gene))).mean(axis=1)

r2 = np.corrcoef(g.T)[cause] ** 2
cases = {"the same SNP": (cause, people), f"SNP 50 (r2 = {r2[49]:.2f})": (49, people),
         f"SNP 31 (r2 = {r2[30]:.2f})": (30, people), "the same SNP, gene in 200 people": (cause, 200)}
stories = pd.DataFrame({name: average_stories(*case) for name, case in cases.items()}, index=["H0", "H1", "H2", "H3", "H4"]).T
print(stories.round(2).to_string())

fig, ax = plt.subplots(figsize=(10, 3.4))
left = np.zeros(len(stories))
for story, colour, label in [("H0", "light", "H0 nothing"), ("H1", "grey", "H1 only the disease"), ("H2", "purple", "H2 only the gene"), ("H3", "orange", "H3 two SNPs"), ("H4", "green", "H4 the same SNP")]:
    ax.barh(stories.index, stories[story], left=left, color=plots.PALETTE[colour], label=label)
    left += stories[story].to_numpy()
ax.invert_yaxis()
ax.set(xlabel="average probability", title="the gene is changed by ...")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "same_snp")

# %% [markdown]
# **What you see.**
#
# - The same SNP, and a clearly different one (SNP 50): the method gives the right answer.
# - SNP 31 is a *different* cause, but it is nearly always inherited together with SNP 30. The method says "the same SNP" with almost 90%. From these data nobody can tell them apart. So "the same SNP" means "the same SNP or a very close friend".
# - The gene measured in only 200 people: $H_1$, "only the disease", gets most of the weight. That is not evidence against the gene. The study of the gene was too small.
#
# Two more limits. The method again assumes one cause for each trait; Wallace (2021) recommends to combine it with SuSiE when there are more. And the same SNP for both does not prove that the gene causes the disease. The SNP can change two things that have nothing to do with each other.

# %% [markdown]
# ## 3. Many weak signals: real, or a bias?
#
# In Module 24 the inflation factor $\lambda$ was 1 if nothing was wrong. But if thousands of SNPs have tiny real effects (a **polygenic** trait), $\lambda$ is also above 1. How can we tell this from a bias, such as mixed populations?
#
# The trick (Bulik-Sullivan et al. 2015): a SNP with many friends in LD also picks up *their* effects. Its **LD score** is $\ell_j = \sum_k r_{jk}^2$, the sum of the squared [correlations](../../../docs/terms/correlation.md) with all SNPs around it. Then (eq. (43.5)):
#
# $$\mathbb E[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + 1 + N a$$
#
# where $\chi^2_j = z_j^2$ is the [test statistic](../../../docs/terms/test-statistic.md) of SNP $j$, $N$ the number of people, $M$ the number of SNPs, $h^2$ the **[heritability](../../../docs/terms/heritability.md)** (the part of the variance of the trait that the SNPs explain), and $a$ the bias. Real effects make a **slope**. A bias lifts all SNPs in the same way: it moves the **intercept**. From the slope we get (eq. (43.6)):
#
# $$\hat h^2 = \frac{M}{N} \times \text{slope}$$
#
# We make two studies with 3000 people from two populations. Trait 1 is polygenic with $h^2 = 0.3$. Trait 2 has no genes at all, but it is higher in one population, for example because of the food.

# %%
people, blocks, size = 3000, 100, 20
population = np.repeat([0, 1], people // 2)
parts = []
for rho in rng.uniform(0, 0.97, blocks):                                                # each block has its own strength of LD
    shift = rng.normal(0, 0.12, size)                                                   # SNPs differ in frequency between the populations
    parts.append(np.vstack([genotypes(people // 2, size, rho, -shift / 2), genotypes(people // 2, size, rho, shift / 2)]))
ld_score = np.concatenate([np.sum(np.corrcoef(part.T) ** 2, axis=0) for part in parts])
big = np.hstack(parts)
big = (big - big.mean(axis=0)) / big.std(axis=0)
m = big.shape[1]

repeats = 100
polygenic = big @ rng.normal(0, np.sqrt(0.3 / m), (m, repeats)) + rng.normal(0, np.sqrt(0.7), (people, repeats))
biased = 0.5 * population[:, None] + rng.normal(size=(people, repeats))

def chi_squares(traits):
    effect, se = scan(big, traits)
    return (effect / se) ** 2

fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
rows = {}
groups = np.array_split(np.argsort(ld_score), 20)
for ax, (name, traits) in zip(axes, {"1: polygenic": polygenic, "2: two populations": biased}.items()):
    chi2 = chi_squares(traits)
    slope, intercept = np.polyfit(ld_score, chi2, 1)
    rows[name] = {"lambda": np.mean(np.median(chi2, axis=0)) / stats.chi2.ppf(0.5, 1), "intercept": intercept.mean(), "heritability": m / people * slope.mean()}
    ax.scatter([ld_score[group].mean() for group in groups], [chi2[group].mean() for group in groups], color=plots.PALETTE["blue"], s=30)
    ax.plot([0, ld_score.max()], intercept.mean() + slope.mean() * np.array([0, ld_score.max()]), color=plots.PALETTE["red"])
    ax.axhline(1, color="black", ls=":")
    ax.set(title=f"trait {name}", xlabel="LD score")
axes[0].set_ylabel("average chi-square")
course.show(fig, "ld_score")
print(pd.DataFrame(rows).T.round(2).to_string())

# %% [markdown]
# **What you see.** Both traits have nearly the same $\lambda$, about 1.8. With $\lambda$ alone we could not tell them apart. The LD score can:
#
# - Trait 1: the line goes up, and the intercept is close to 1. The heritability comes out a little below the true 0.3.
# - Trait 2: the line is flat, and the intercept is about 1.8. No heritability, only bias.
#
# In real GWAS with many people, Bulik-Sullivan et al. (2015) found that most of the inflation comes from polygenic traits, not from bias.
#
# ### Example 3: Heritability from a slope
#
# **Goal.** One million SNPs, 100,000 people, slope 0.03. What is the heritability?

# %%
print(f"{1e6 / 1e5 * 0.03:.2f}")

# %% [markdown]
# **What you see.** 0.30. The SNPs explain 30% of the differences between the people in this study. It does not say that 30% of the trait of one person is genetic, and it can differ in another population.

# %% [markdown]
# ## 4. Does X cause Y, if some SNPs break the rules?
#
# In Example 5 of Module 24, SNPs for cholesterol worked like a natural experiment: people get them at random. The usual estimate (IVW) needs that all SNPs act on the disease *only through* cholesterol. A SNP with a second path (**pleiotropy**) breaks the rule.
#
# Two estimates are more careful:
#
# - **MR-Egger** (Bowden et al. 2015) adds an intercept (eq. (43.7)): $\hat\beta_j = \beta_0 + \beta\,\hat\gamma_j + \epsilon_j$, where $\hat\gamma_j$ is the effect of SNP $j$ on X, $\hat\beta_j$ its effect on Y, $\beta$ the causal effect, and $\beta_0$ the average of the second paths. It can handle bad SNPs, if the second path has nothing to do with the strength $\hat\gamma_j$.
# - **Weighted median** (Bowden et al. 2016): each SNP gives its own answer $\hat\beta_j/\hat\gamma_j$, and we take the middle one. It is right as long as the good SNPs have more than half of the weight.
#
# We test all three in four worlds. The true effect is 0.3, with 30 SNPs and 1000 studies in each world.

# %%
def three_answers(bad, linked=False, snps=30, se=0.01):
    """`bad`: part of the SNPs with a second path; `linked`: the second path is larger for strong SNPs."""
    on_x = rng.uniform(0.05, 0.2, snps)
    second_path = np.where(np.arange(snps) < bad * snps, 0.25 * on_x if linked else rng.uniform(0.01, 0.05, snps), 0)
    on_y = 0.3 * on_x + second_path + rng.normal(0, se, snps)
    on_x = on_x + rng.normal(0, 0.003, snps)                                            # we see only an estimate
    ratio, weight = on_y / on_x, on_x ** 2
    order = np.argsort(ratio)
    middle = np.searchsorted(np.cumsum(weight[order]), weight.sum() / 2)
    return np.sum(on_x * on_y) / np.sum(weight), np.polyfit(on_x, on_y, 1)[0], ratio[order][middle]

worlds = {"all SNPs good": (0, False), "30% bad": (0.3, False), "70% bad": (0.7, False), "70% bad, strong SNPs more": (0.7, True)}
answers = {name: np.array([three_answers(*world) for _ in range(1000)]) for name, world in worlds.items()}
fig, axes = plt.subplots(1, 4, figsize=(15, 3.8), sharey=True)
for ax, (name, values) in zip(axes, answers.items()):
    boxes = ax.boxplot(values, showfliers=False, patch_artist=True, medianprops={"color": "black"}, tick_labels=["IVW", "Egger", "median"])
    for box, colour in zip(boxes["boxes"], ("orange", "green", "purple")):
        box.set_facecolor(plots.PALETTE[colour])
    ax.axhline(0.3, color="black", ls="--")
    ax.set_title(name)
axes[0].set_ylabel("estimate (truth 0.3)")
course.show(fig, "bad_snps")
print(pd.DataFrame({name: values.mean(axis=0) for name, values in answers.items()}, index=["IVW", "Egger", "median"]).T.round(2).to_string())

# %% [markdown]
# **What you see.**
#
# - All SNPs good: all three are right. IVW is the most exact, Egger the least.
# - 30% bad: IVW is too high. The median is much closer, but not perfect. Egger is right on average, but its box is wide: a single study can be far off.
# - 70% bad: now the median fails too. Egger still works, because the second path has nothing to do with the strength of the SNP.
# - 70% bad, and strong SNPs have a stronger second path: all three are wrong, and they nearly *agree*. Agreement is a good sign, not a proof.
#
# **In real life.** Bowden et al. (2016) looked at "good" cholesterol (HDL) and heart disease. The usual estimate said that HDL protects. The median and MR-Egger said: no effect, and this fits the experiments. So always report several estimates. If they agree, good. If not, say so. Module 56 shows how to find single bad SNPs.

# %% [markdown]
# ## 5. The winner's curse
#
# In a GWAS we report only SNPs that pass a strict threshold. A SNP with a middle-sized effect passes only if chance made its estimate larger. So the reported effects are too large (Zhong and Prentice 2008). The average after selection is (eq. (43.8)):
#
# $$\mathbb E[\hat\beta \mid \hat\beta > c] = \beta + s\,\frac{\varphi(c/s-\beta/s)}{1-\Phi(c/s-\beta/s)}$$
#
# where $\beta$ is the true effect, $s$ the standard error, $c$ the smallest estimate that is significant, and $\varphi$ and $\Phi$ are the density and the distribution function of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md). The fraction is the average of a normal curve after its lower part is cut off.

# %%
c = stats.norm.isf(5e-8 / 2)                                                            # 5.45 standard errors
def after_selection(z):
    return z + stats.norm.pdf(c - z) / stats.norm.sf(c - z)

estimates = rng.normal(4, 1, 1_000_000)                                                 # true effect: 4 standard errors
reported = estimates[estimates > c]
z = np.linspace(2, 9, 100)
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
bins = np.linspace(0, 8.5, 86)
axes[0].hist(estimates, bins, color=plots.PALETTE["grey"], label="all studies")
axes[0].hist(reported, bins, color=plots.PALETTE["red"], label="significant")
axes[0].axvline(4, color="black", label="truth")
axes[0].set(xlabel="estimate / standard error", ylabel="studies", title="one SNP, a million studies")
axes[0].legend()
axes[1].plot(z, after_selection(z) / z, color=plots.PALETTE["red"], lw=2.5)
axes[1].axhline(1, color="black", ls="--")
axes[1].set(xlabel="true effect / standard error", ylabel="reported / true effect", title="how much too large? eq. (43.8)")
course.show(fig, "winners_curse")
print(f"significant: {np.mean(estimates > c):.1%}; their average {reported.mean():.2f}, formula {after_selection(4):.2f}, truth 4")

# %% [markdown]
# **What you see.** Only a few studies find this SNP, and all of them report an effect that is too large, by almost one half. For very strong SNPs (right side of the right figure) the problem is gone.
#
# ### Example 4: Planning the next study
#
# **Goal.** We believe the reported effect and plan a new study with 80% [power](../../../docs/terms/power.md). What power do we really have?

# %%
needed = stats.norm.isf(0.025) + stats.norm.isf(0.2)                                    # 80% power needs a true effect of 2.8 standard errors
real = 4 * needed / after_selection(4)                                                  # we plan for the reported effect, the truth is smaller
print(f"real power {stats.norm.sf(stats.norm.isf(0.025) - real):.0%}")

# %% [markdown]
# **What you see.** Only about 48%, not 80%. The new study fails in half of the cases although the SNP is real.
#
# Palmer and Pe'er (2017) looked at 39 real studies that reported their sample sizes well. After the correction for the winner's curse, 458 of 707 places should replicate. 457 did.

# %% [markdown]
# ## 6. What to do when
#
# | Situation | Do this |
# |---|---|
# | a tower of hits | report the credible set, not only the best SNP |
# | more than one cause is possible | SuSiE or FINEMAP, with LD from the same population |
# | "the gene next to it" | colocalise with the expression of *all* genes near it |
# | $\lambda$ above 1 | LD score regression: look at the intercept |
# | "X causes Y" from SNPs | IVW, Egger and median together; Module 56 for single bad SNPs |
# | planning a replication | shrink the effect first |

# %% [markdown]
# ## What to take away
#
# 1. A GWAS finds places. The best SNP is often not the cause.
# 2. Two towers in one place can have two causes.
# 3. Real weak effects make a slope with the LD score; bias moves the intercept.
# 4. No estimate from natural experiments is safe in all worlds. Compare several.
# 5. The effect that made you notice a SNP is usually too large.
#
# ## Sources
#
# - Benner C, et al. (2016). FINEMAP: efficient variable selection using summary data from genome-wide association studies. *Bioinformatics* 32(10):1493-1501. [doi](https://doi.org/10.1093/bioinformatics/btw018)
# - Bowden J, Davey Smith G, Burgess S (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *International Journal of Epidemiology* 44(2):512-525. [doi](https://doi.org/10.1093/ije/dyv080)
# - Bowden J, Davey Smith G, Haycock PC, Burgess S (2016). Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genetic Epidemiology* 40(4):304-314. [doi](https://doi.org/10.1002/gepi.21965)
# - Bulik-Sullivan BK, et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics* 47(3):291-295. [doi](https://doi.org/10.1038/ng.3211)
# - Claussnitzer M, et al. (2015). FTO obesity variant circuitry and adipocyte browning in humans. *New England Journal of Medicine* 373(10):895-907. [doi](https://doi.org/10.1056/NEJMoa1502214)
# - Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genetics* 10(5):e1004383. [doi](https://doi.org/10.1371/journal.pgen.1004383)
# - Maller JB, et al. (2012). Bayesian refinement of association signals for 14 loci in 3 common diseases. *Nature Genetics* 44(12):1294-1301. [doi](https://doi.org/10.1038/ng.2435)
# - Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)
# - Schaid DJ, Chen W, Larson NB (2018). From genome-wide associations to candidate causal variants by statistical fine-mapping. *Nature Reviews Genetics* 19(8):491-504. [doi](https://doi.org/10.1038/s41576-018-0016-z)
# - Smemo S, et al. (2014). Obesity-associated variants within FTO form long-range functional connections with IRX3. *Nature* 507(7492):371-375. [doi](https://doi.org/10.1038/nature13138)
# - Wakefield J (2009). Bayes factors for genome-wide association studies: comparison with P-values. *Genetic Epidemiology* 33(1):79-86. [doi](https://doi.org/10.1002/gepi.20359)
# - Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genetics* 17(9):e1009440. [doi](https://doi.org/10.1371/journal.pgen.1009440)
# - Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable selection in regression, with application to genetic fine mapping. *Journal of the Royal Statistical Society B* 82(5):1273-1300. [doi](https://doi.org/10.1111/rssb.12388)
# - Zhong H, Prentice RL (2008). Bias-reduced estimators and confidence intervals for odds ratios in genome-wide association studies. *Biostatistics* 9(4):621-634. [doi](https://doi.org/10.1093/biostatistics/kxn001)
#
# **Next:** [Module 56 Instruments, mediation and heritability](56_instruments_mediation_heritability.ipynb).
