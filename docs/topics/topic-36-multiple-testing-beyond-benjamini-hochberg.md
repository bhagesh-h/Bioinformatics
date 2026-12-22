# Topic 36: Multiple testing beyond Benjamini-Hochberg

**Notebook:** `36` [Python](../../statsPy/notebooks/core/36_modern_multiple_testing.ipynb) | [R](../../statsR/notebooks/core/36_modern_multiple_testing.Rmd), step 42 of 72 in the [reading order](../guide/reading-order.md).

## The question

Topic 8 gave you [BH](../terms/benjamini-hochberg.md). BH treats every hypothesis as exchangeable and assumes a
dependence structure you cannot check. What do you use when neither holds?

## Key equations

**[Weighted BH](../terms/weighted-bh-and-independent-filtering.md).** Attach a non-negative weight $w_i$ to each hypothesis, with

$$\frac{1}{m}\sum_{i=1}^m w_i = 1, \tag{36.1}$$

where $m$ is the number of hypotheses and $w_i$ the weight of hypothesis $i$:
a weight of 2 halves its [p-value](../terms/p-value.md), so the average weight must be 1 for the
budget to balance.

Then apply BH to the weighted p-values $p_i / w_i$. [FDR](../terms/false-discovery-rate.md) control survives for any
weights chosen **independently of the p-values**. That independence is the whole
game: weights from the data you are testing invalidate the guarantee.

**Independent hypothesis weighting (IHW).** Choose the weights from a [covariate](../terms/covariate.md)
$X_i$ that is informative about [power](../terms/power.md) but independent of $p_i$ under the null.
Mean expression is the canonical choice in RNA-seq. IHW stratifies on $X$, then
learns weights by cross-weighting: hypotheses are split into $K$ folds, and the
weights applied to fold $k$ are estimated from the other folds,

$$\hat{w}^{(k)} = \arg\max_{w}\ \#\{\text{rejections in folds} \ne k\}, \tag{36.2}$$

which keeps the weights independent of the p-values they are applied to and
gives finite-sample FDR control.[^ihw]

Independent filtering (Topic 8) is the special case $w_i \in \{0, c\}$: a hard
in-or-out weight. IHW is the smooth version, and recovers power that a binary
filter discards.

**E-values.** An [e-value](../terms/e-value-multiple-testing.md) is a non-negative statistic with

$$\mathbb{E}_{H_0}[e] \le 1. \tag{36.3}$$

where $e$ is the e-value, $H_0$ the [null hypothesis](../terms/null-and-alternative-hypothesis.md), and
$\mathbb{E}_{H_0}$ the average over data generated under $H_0$. By Markov's
inequality $\Pr_{H_0}(e \ge 1/\alpha) \le \alpha$, so an e-value of 20 is
evidence at level 0.05.

Whereas a p-value is calibrated by its tail probability, an e-value is
calibrated by its mean, which makes e-values **combine by averaging** and remain
valid under arbitrary dependence. The e-BH procedure sorts $e_{(1)} \ge \cdots
\ge e_{(m)}$ and rejects the $k^*$ largest, where

$$k^* = \max\Big\{k : \frac{m}{k\,\alpha} \le e_{(k)}\Big\}. \tag{36.4}$$

e-BH controls FDR at $\alpha$ **for any dependence whatsoever**, which BH does
not.[^ebh] A p-value can be converted to an e-value, at a cost in power.

**[Knockoffs](../terms/knockoff-filter.md).** Construct synthetic variables $\tilde{X}_j$ that reproduce the
[covariance](../terms/covariance.md) structure of $X$ but are conditionally independent of the response.
For a feature statistic $Z_j$ (a [lasso](../terms/lasso-and-ridge-regression.md) coefficient magnitude, say) define

$$W_j = Z_j - \tilde{Z}_j, \tag{36.5}$$

which is symmetric about zero for null features. The knockoff+ threshold is

$$\tau = \min\Big\{ t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha \Big\}, \tag{36.6}$$

where $Z_j$ and $\tilde Z_j$ are the importance statistics of feature $j$ and
of its knockoff copy, $W_j$ their difference (large and positive when the real
feature beats its fake twin), $t$ a candidate threshold, $\#\{\cdot\}$ "the
number of features with", $\alpha$ the target FDR, and $\tau$ (tau) the chosen
threshold.

![Knockoff statistics](../figures/topics/t36_knockoffs.png)

*Null features give $W_j$ symmetric around 0; real features give large positive $W_j$. The count below $-\tau$ estimates how many selections above $+\tau$ are false.*

Rejecting $\{j : W_j \ge \tau\}$ controls FDR in finite samples with **no
assumption of [independence](../terms/independence-of-observations.md) between features**. The denominator counts
discoveries; the numerator estimates false ones from the negative side of a
distribution that is symmetric under the null. Knockoffs are [randomised](../terms/randomisation.md), so
repeated runs disagree; derandomised knockoffs aggregate several runs through
e-values (36.3) to fix this.[^knock]

## Decision rules

1. Genome-scale testing with an informative, null-independent covariate
   (mean expression, [variance](../terms/variance.md), prior evidence) $\rightarrow$ IHW.
2. Strong or unknown dependence between tests $\rightarrow$ e-BH, or BY if you
   want the classical route.
3. Selecting features in a regression where the features are correlated
   $\rightarrow$ knockoffs, derandomised if the instability matters.
4. Never derive weights from the p-values you are about to adjust.

## Why this topic matters

**The decision it supports:** Use covariates, groups or knockoffs to gain power under FDR control.

**What goes wrong without it:** [Uniform](../terms/uniform-distribution.md) BH wastes power or misses structure.

## Sources

[^ihw]: Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nature Methods* 13:577-580.
[^ebh]: Wang R, Ramdas A (2022). False discovery rate control with e-values. *Journal of the Royal Statistical Society B* 84(3):822-852.
[^knock]: Barber RF, Candes EJ (2015). Controlling the false discovery rate via knockoffs. *Annals of Statistics* 43(5):2055-2085. Ren Z, Barber RF (2024). Derandomised knockoffs. *JRSS B* 86(1):122-154.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 35: Reproducible statistical workflows](topic-35-reproducible-statistical-workflows.md) | Next: [Topic 37: Measurement error, attenuation, and regression to the mean](topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
