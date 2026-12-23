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
# # Module 51: Mixtures, the EM algorithm, and information
#
# **Curriculum link:** Topic 51, equations (51.1)-(51.6)
# ([Topic 51](../../../docs/topics/topic-51-mixtures-the-em-algorithm-and-information.md))
# **Assumes:** `04`, `10`, `48`.
# **Reading order:** step 31 of 74, about 60 minutes.
#
# **Next:** [Module 19 Batch effects](19_batch_effects.ipynb).

# %% [markdown]
# ## Where we are
#
# Some measurements come from two or more hidden groups mixed together: a
# surface marker that is "off" in some cells and "on" in others, a
# methylation site that is unmethylated on one [allele](../../../docs/terms/allele.md) and methylated on the
# other. The [histogram](../../../docs/terms/histogram.md) has two humps, and we want to know the groups without
# being told who belongs where. A **[mixture model](../../../docs/terms/mixture-model-and-em.md)** describes this, and the
# **EM algorithm** fits it by alternating two easy steps. The same EM idea
# fits the [hidden Markov models](../../../docs/terms/hidden-markov-model.md) of Module 50.
#
# The second half of the module measures **information**: how uncertain a
# distribution is ([entropy](../../../docs/terms/entropy.md)), how different two distributions are (KL
# divergence), and how much one variable tells you about another (mutual
# information), which catches relationships that [correlation](../../../docs/terms/correlation.md) misses.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Gaussian](../../../docs/terms/normal-distribution.md) mixture models, eq. (51.1) | |
# | the EM algorithm: responsibilities and weighted updates, eq. (51.2) | `sklearn.mixture.GaussianMixture` as the reference |
# | label switching; choosing the number of groups with [BIC](../../../docs/terms/aic-and-bic.md) | |
# | entropy, and the methylation entropy used in clock papers, eqs. (51.3)-(51.4) | |
# | [KL divergence](../../../docs/terms/kullback-leibler-divergence.md) as an expected log ratio, eq. (51.5) | |
# | [mutual information](../../../docs/terms/mutual-information.md) for non-linear association, eq. (51.6) | `np.histogram2d` |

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
from scipy import stats                  # scipy.stats: distributions
from sklearn.mixture import GaussianMixture   # scikit-learn: reference mixture fit
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots        # course library

course.setup("51_mixtures_and_information")
rng = np.random.default_rng(51)

# %% [markdown]
# ## 1. Two hidden groups: a Gaussian mixture
#
# A flow cytometry marker (on the arcsinh scale, Topic 22) is measured in
# 2,000 cells. About 30% of cells express it. A **Gaussian mixture** says
# each value comes from component $k$ with probability $\pi_k$, and within
# that component it is normal (eq. (51.1)):
#
# $$f(y) = \sum_{k=1}^{K} \pi_k\, \phi(y;\, \mu_k, \sigma_k^2)$$
#
# where $K$ is the number of components, $\pi_k$ the mixing proportions
# (they add up to 1), and $\phi(y; \mu, \sigma^2)$ the normal density with
# mean $\mu$ and [variance](../../../docs/terms/variance.md) $\sigma^2$.

# %%
is_positive = rng.random(2000) < 0.3
marker = np.where(is_positive, rng.normal(3.0, 0.6, 2000), rng.normal(1.0, 0.5, 2000))

# %% [markdown]
# ## 2. Fitting it: the EM algorithm
#
# If we knew which cell belonged to which group, fitting would be easy: a mean
# and an SD per group. If we knew the parameters, we could work out each
# cell's chance of belonging to each group. **EM** (expectation-maximisation;
# Dempster et al. 1977) alternates the two (eq. (51.2)):
#
# $$\text{E-step: } \gamma_{ik} = \frac{\pi_k\,\phi(y_i; \mu_k, \sigma_k^2)}{\sum_{l}\pi_l\,\phi(y_i; \mu_l, \sigma_l^2)}, \qquad \text{M-step: } \pi_k = \frac{1}{n}\sum_i \gamma_{ik},\quad \mu_k = \frac{\sum_i \gamma_{ik} y_i}{\sum_i \gamma_{ik}},\quad \sigma_k^2 = \frac{\sum_i \gamma_{ik}(y_i - \mu_k)^2}{\sum_i \gamma_{ik}}$$
#
# where $\gamma_{ik}$, the **responsibility**, is the probability that cell
# $i$ belongs to component $k$ given the current parameters, and $n$ the
# number of cells. The M-step is a weighted mean and variance, each cell
# counted by its responsibility. Each round can only raise the
# log-likelihood, so EM climbs steadily to a maximum (perhaps a local one:
# try a few starting points).

# %%
# Saved in the course library as biostat/mixtures.py
def gaussian_mixture_em(y, n_components, rng, max_steps=500, tolerance=1e-8):
    """Fit a 1-D Gaussian mixture by EM (eqs. (51.1)-(51.2)).
    Returns weights, means, sds (sorted by mean), the responsibilities,
    the log-likelihood after each step, and the number of parameters."""
    y = np.asarray(y, dtype=float)
    means = rng.choice(y, n_components, replace=False)            # start: random data points
    sds = np.full(n_components, np.std(y))
    weights = np.full(n_components, 1 / n_components)
    history = []
    for _ in range(max_steps):
        density = weights * stats.norm.pdf(y[:, None], means, sds)          # cells x components
        total = density.sum(axis=1, keepdims=True)
        history.append(np.sum(np.log(total)))
        responsibility = density / total                                     # E-step
        size = responsibility.sum(axis=0)                                    # M-step
        weights = size / len(y)
        means = (responsibility * y[:, None]).sum(axis=0) / size
        sds = np.sqrt((responsibility * (y[:, None] - means) ** 2).sum(axis=0) / size)
        if len(history) > 1 and history[-1] - history[-2] < tolerance:
            break
    order = np.argsort(means)                  # fix the labels: component 1 has the lowest mean
    return {"weights": weights[order], "means": means[order], "sds": sds[order],
            "responsibility": responsibility[:, order], "loglik": np.array(history),
            "n_parameters": 3 * n_components - 1}

# %% [markdown]
# `stats.norm.pdf(y[:, None], means, sds)` evaluates every cell under every
# component at once (cells in rows, components in columns). The last lines
# sort the components by their means. Without that, a refit could call the
# "on" group component 1 one time and component 2 the next: **label
# switching**. The labels carry no meaning of their own. (Sorting is enough
# here; for Bayesian mixtures it can fail, Stephens 2000.)

# %%
mixture = gaussian_mixture_em(marker, 2, rng)
reference = GaussianMixture(2, random_state=0).fit(marker[:, None])
order = np.argsort(reference.means_.ravel())
course.show_table(pd.DataFrame({
    "EM by hand": np.concatenate([mixture["weights"], mixture["means"], mixture["sds"]]),
    "scikit-learn": np.concatenate([reference.weights_[order], reference.means_.ravel()[order],
                                    np.sqrt(reference.covariances_.ravel()[order])]),
    "truth": [0.7, 0.3, 1.0, 3.0, 0.5, 0.6]},
    index=["weight off", "weight on", "mean off", "mean on", "SD off", "SD on"]), digits=3)
called_on = mixture["responsibility"][:, 1] > 0.5
print(f"cells called 'on': {called_on.mean():.1%};  agreement with the true group: {np.mean(called_on == is_positive):.1%}")

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
grid = np.linspace(marker.min(), marker.max(), 300)
left.hist(marker, bins=60, density=True, color=plots.PALETTE["light"])
for k, colour in enumerate(["blue", "red"]):
    left.plot(grid, mixture["weights"][k] * stats.norm.pdf(grid, mixture["means"][k], mixture["sds"][k]),
              color=plots.PALETTE[colour], label=f"component {k + 1}")
left.set_xlabel("marker (arcsinh)")
left.set_ylabel("density")
left.set_title("Two Gaussian components fitted by EM")
left.legend(fontsize=8)
right.plot(mixture["loglik"], "o-", markersize=3, color=plots.PALETTE["blue"])
right.set_xlabel("EM step")
right.set_ylabel("log-likelihood")
right.set_title("Each EM step raises the log-likelihood")
course.show(fig, "mixture_em")

# %% [markdown]
# **What you see.** Our EM and scikit-learn agree to about two decimals (they
# stop at slightly different points), and both recover the true proportions,
# means and SDs. Calling a cell "on" when its responsibility passes 0.5
# matches the true groups for most cells; the rest sit in the overlap, where
# no rule can be sure. The responsibility says how sure we are, which a hard
# gate does not. Lo et al. (2008) gate real flow cytometry data with a mixture
# model fitted by EM. The log-likelihood rises at every step and flattens out.
#
# **How many components?** The log-likelihood always rises with more
# components, so use BIC (Module 48), with $3K - 1$ parameters:

# %%
bic = {k: -2 * gaussian_mixture_em(marker, k, rng)["loglik"][-1] + (3 * k - 1) * np.log(len(marker)) for k in (1, 2, 3, 4)}
print("BIC by number of components:", {k: round(float(v), 1) for k, v in bic.items()})

# %% [markdown]
# **What you see.** BIC is lowest at 2 components, the true number.

# %% [markdown]
# ### Example 1: One cell's responsibility by hand
#
# **Goal.** Using the fitted mixture, compute by eq. (51.2) the probability
# that a cell with marker value 2.0 is "on".

# %%
value = 2.0
weighted = mixture["weights"] * stats.norm.pdf(value, mixture["means"], mixture["sds"])
print(f"P(on | marker = 2.0) = {weighted[1] / weighted.sum():.3f}")

# %% [markdown]
# **What you see.** A probability well away from 0 and 1.
#
# **Why.** A value of 2.0 sits between the two humps, so either group could
# have produced it; the responsibility weighs each group's height there by
# how common the group is.

# %% [markdown]
# ## 3. Entropy: how uncertain is a distribution?
#
# **Entropy** measures how unpredictable a variable is (eq. (51.3)):
#
# $$H(X) = -\sum_x p(x) \log_2 p(x)$$
#
# where $p(x)$ is the probability of outcome $x$; the unit is bits when the
# log is base 2. A coin that always lands heads has $H = 0$; a fair coin has
# $H = 1$ bit, the most for two outcomes.
#
# Methylation clock papers summarise a whole methylome by its **normalised
# Shannon entropy** (Hannum et al. 2013) (eq. (51.4)). Each [CpG](../../../docs/terms/cpg.md) $j$ has a
# methylation level $\beta_j$ between 0 and 1, read as the chance that a copy
# is methylated:
#
# $$H_{\text{methylome}} = \frac{1}{N}\sum_{j=1}^{N} \Big[-\beta_j \log_2 \beta_j - (1 - \beta_j)\log_2(1 - \beta_j)\Big]$$
#
# where $N$ is the number of CpGs. Each term is between 0 (fully methylated or
# unmethylated: certain) and 1 (half methylated: most uncertain). With age,
# sites drift toward intermediate values, and entropy rises. The link is clear
# but weak: Hannum et al. (2013) found a correlation of 0.21 between entropy
# and age in blood. (Jenkinson et al. 2017 compute entropy from sequencing
# reads.)

# %%
# Saved in the course library as biostat/mixtures.py
def entropy(probabilities):
    """Shannon entropy in bits (eq. (51.3)); zero probabilities contribute 0."""
    p = np.asarray(probabilities, dtype=float)
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p))) + 0.0      # + 0.0 turns -0.0 into 0.0

def methylome_entropy(beta):
    """Normalised Shannon entropy of a set of methylation levels (eq. (51.4))."""
    beta = np.clip(np.asarray(beta, dtype=float), 1e-12, 1 - 1e-12)
    return np.mean(-beta * np.log2(beta) - (1 - beta) * np.log2(1 - beta))

# %%
print(f"entropy: certain coin {entropy([1, 0]):.2f} bits, fair coin {entropy([0.5, 0.5]):.2f}, "
      f"fair four-sided die {entropy([0.25] * 4):.2f}")
young = rng.beta(0.5, 0.5, 5000)                     # most sites near 0 or 1
drift = 0.15                                          # older: sites drift toward the middle
old = (1 - drift) * young + drift * rng.beta(2, 2, 5000)
print(f"methylome entropy: young {methylome_entropy(young):.3f}, old {methylome_entropy(old):.3f}")

# %% [markdown]
# **What you see.** One fair four-sided die carries 2 bits, two coins' worth.
# The "old" methylome, whose sites have drifted toward the middle, has a
# higher entropy: it carries less definite information per site.

# %% [markdown]
# ## 4. KL divergence: how different are two distributions?
#
# The **Kullback-Leibler divergence** from $q$ to $p$ is the average of
# $\log p(x)/q(x)$ when $x$ comes from $p$ (eq. (51.5)):
#
# $$D_{\text{KL}}(p \,\|\, q) = \sum_x p(x) \log\frac{p(x)}{q(x)} \;\ge\; 0$$
#
# where $p$ and $q$ are two distributions over the same outcomes. It is 0
# only when they are equal, and it is not symmetric. It is the expected
# log-likelihood ratio: how much evidence per observation, on average, data
# from $p$ give against $q$. That makes it the natural link to [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md):
# maximising a likelihood is the same as minimising the KL divergence from
# the data's distribution to the model.

# %%
p = np.array([0.5, 0.3, 0.2])
q = np.array([0.4, 0.4, 0.2])
kl_pq = np.sum(p * np.log(p / q))
kl_qp = np.sum(q * np.log(q / p))
print(f"KL(p || q) = {kl_pq:.4f} nats, KL(q || p) = {kl_qp:.4f} nats: not symmetric")

# %% [markdown]
# **What you see.** Two small, unequal numbers: swapping $p$ and $q$ changes
# the answer. With natural logs the unit is the nat; divide by $\log 2$ for
# bits.

# %% [markdown]
# ## 5. Mutual information: association that correlation misses
#
# **Mutual information** is the KL divergence between the joint
# distribution of $X$ and $Y$ and what it would be if they were independent
# (eq. (51.6)):
#
# $$I(X; Y) = \sum_{x, y} p(x, y) \log_2\frac{p(x, y)}{p(x)\,p(y)}$$
#
# where $p(x, y)$ is the joint probability and $p(x)$, $p(y)$ the marginal
# ones. It is zero only for independence, and it detects any kind of
# dependence, not just straight lines. For continuous data we estimate it
# by binning both variables (a 2-D histogram); the estimate is [biased](../../../docs/terms/bias.md)
# upwards, so we compare it with values from shuffled data, which show what
# "no association" gives.

# %%
# Saved in the course library as biostat/mixtures.py
def mutual_information(x, y, n_bins=10):
    """Binned estimate of the mutual information in bits (eq. (51.6))."""
    counts, _, _ = np.histogram2d(x, y, bins=n_bins)
    joint = counts / counts.sum()
    outer = joint.sum(axis=1, keepdims=True) * joint.sum(axis=0, keepdims=True)
    keep = joint > 0
    return np.sum(joint[keep] * np.log2(joint[keep] / outer[keep]))

# %%
x = rng.uniform(-2, 2, 500)
pairs = {"straight line": 0.8 * x + rng.normal(0, 0.6, 500),
         "U shape": x ** 2 + rng.normal(0, 0.6, 500),
         "no relation": rng.normal(0, 1, 500)}
rows = []
for name, y in pairs.items():
    shuffled = [mutual_information(x, rng.permutation(y)) for _ in range(200)]
    observed = mutual_information(x, y)
    rows.append({"relationship": name, "Pearson r": stats.pearsonr(x, y)[0], "mutual information (bits)": observed,
                 "permutation p": (1 + np.sum(np.array(shuffled) >= observed)) / 201})
course.show_table(pd.DataFrame(rows), digits=3)

fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
for ax, (name, y), row in zip(axes, pairs.items(), rows):
    ax.scatter(x, y, s=6, color=plots.PALETTE["blue"], alpha=0.5)
    ax.set_title(f"{name}: r = {row['Pearson r']:.2f}, MI = {row['mutual information (bits)']:.2f}")
    ax.set_xlabel("x")
axes[0].set_ylabel("y")
course.show(fig, "mutual_information")

# %% [markdown]
# `np.histogram2d(x, y, bins=10)` counts the points in a 10 x 10 grid. **What
# you see.** For the straight line both measures see the association. For the
# U shape the correlation is near 0, yet the mutual information is large and
# the [permutation test](../../../docs/terms/permutation-test.md) is clear: $y$ depends strongly on $x$, just not
# linearly. With no relation, the mutual information is small and no larger
# than in shuffled data. Some gene network tools use mutual information for
# this reason (Steuer et al. 2002; ARACNE, Margolin et al. 2006). It is not
# always worth it: in a comparison on eight expression data sets, a robust
# correlation did as well or better, because most gene pairs that vary
# together do so along a rising or falling line (Song et al. 2012).

# %% [markdown]
# ## What to take away
#
# 1. A mixture model explains a many-humped distribution as hidden groups;
#    EM fits it by alternating responsibilities and weighted means.
# 2. Component labels are arbitrary (label switching); sort them by a
#    parameter. Choose the number of components with BIC.
# 3. Entropy measures uncertainty; methylome entropy rises as sites drift
#    toward 50%.
# 4. KL divergence is the expected log-likelihood ratio between two
#    distributions; it is not symmetric.
# 5. Mutual information detects any dependence, including shapes that
#    correlation misses; judge it against shuffled data.
#
# ## Sources
#
# - Dempster AP, Laird NM, Rubin DB (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society B* 39(1):1-22. [doi](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
# - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
# - Jenkinson G, Pujadas E, Goutsias J, Feinberg AP (2017). Potential energy landscapes identify the information-theoretic nature of the epigenome. *Nature Genetics* 49(5):719-729. [doi](https://doi.org/10.1038/ng.3811)
# - Lo K, Brinkman RR, Gottardo R (2008). Automated gating of flow cytometry data via robust model-based clustering. *Cytometry Part A* 73(4):321-332. [doi](https://doi.org/10.1002/cyto.a.20531)
# - Margolin AA, et al. (2006). ARACNE: an algorithm for the reconstruction of gene regulatory networks in a mammalian cellular context. *BMC Bioinformatics* 7(Suppl 1):S7. [doi](https://doi.org/10.1186/1471-2105-7-S1-S7)
# - Song L, Langfelder P, Horvath S (2012). Comparison of co-expression measures: mutual information, correlation, and model based indices. *BMC Bioinformatics* 13:328. [doi](https://doi.org/10.1186/1471-2105-13-328)
# - Stephens M (2000). Dealing with label switching in mixture models. *Journal of the Royal Statistical Society B* 62(4):795-809. [doi](https://doi.org/10.1111/1467-9868.00265)
# - Steuer R, Kurths J, Daub CO, Weise J, Selbig J (2002). The mutual information: detecting and evaluating dependencies between variables. *Bioinformatics* 18(Suppl 2):S231-S240. [doi](https://doi.org/10.1093/bioinformatics/18.suppl_2.S231)
#
# **Next:** [Module 19 Batch effects](19_batch_effects.ipynb).
