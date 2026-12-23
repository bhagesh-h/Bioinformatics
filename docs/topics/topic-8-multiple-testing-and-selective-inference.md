# Topic 8: Multiple testing and selective inference

**Notebook:** `08` [Python](../../statsPy/notebooks/core/08_multiple_testing.ipynb) | [R](../../statsR/notebooks/core/08_multiple_testing.Rmd), step 16 of 74 in the [reading order](../guide/reading-order.md).

## The question

You tested $G = 20{,}000$ genes. Which error rate matches the claim you want to
make, and over exactly which family?

## Setting

Of $G$ hypotheses, $G_0$ are true nulls. After thresholding:

|  | Not rejected | Rejected | Total |
|---|---|---|---|
| True null | $U$ | $V$ (false positives) | $G_0$ |
| True alternative | $T$ | $S$ | $G - G_0$ |
| Total | $G - R$ | $R$ | $G$ |

## Key equations

**[Family-wise error rate](../terms/family-wise-error-rate.md)**: the probability of *even one* false positive:

$$\mathrm{FWER} = \Pr(V \ge 1). \tag{8.1}$$

where $V$ is the number of true [null hypotheses](../terms/null-and-alternative-hypothesis.md) rejected in one
experiment, a false positive count.

**[False discovery rate](../terms/false-discovery-rate.md)**: the expected *proportion* of rejections that are false:

$$\mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]. \tag{8.2}$$

where $V$ is the number of true null hypotheses rejected (false
discoveries) and $R$ the total number rejected in one experiment; both are
random, so FWER and FDR are averages over repeated experiments.

The $\max(R,1)$ defines $V/R := 0$ when nothing is rejected. FDR is the right
target for discovery screens (you will follow up a list, and you can tolerate a
known fraction of duds); FWER is right for a small number of confirmatory
claims, each of which must stand alone.

**[Bonferroni](../terms/bonferroni-correction.md).** Reject $H_g$ if $p_g \le \alpha/G$. By the union bound,

$$\mathrm{FWER} \le \sum_{g \in \mathcal{H}_0}\Pr(p_g \le \alpha/G) \le G_0\frac{\alpha}{G} \le \alpha, \tag{8.3}$$

with **no [independence](../terms/independence-of-observations.md) assumption whatsoever**: its great virtue. Šidák,
$\alpha_{\text{Šid}} = 1-(1-\alpha)^{1/G}$, is slightly less conservative but
requires independence.

**Holm's step-down** is uniformly more powerful than Bonferroni and equally
assumption-free. Sort $p_{(1)} \le \dots \le p_{(G)}$; reject
$H_{(1)},\dots,H_{(k-1)}$ where

$$k = \min\Big\{ j : p_{(j)} > \frac{\alpha}{G - j + 1} \Big\}. \tag{8.4}$$

**There is never a reason to use Bonferroni instead of Holm** when you want
FWER: Holm rejects everything Bonferroni does, and sometimes more.

**[Benjamini-Hochberg](../terms/benjamini-hochberg.md).** Find

$$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\} \tag{8.5}$$

and reject $H_{(1)},\dots,H_{(k)}$. Under independence or positive regression
dependence (PRDS - which covers the common case of features positively
correlated through shared biology),

$$\mathrm{FDR} \le \frac{G_0}{G}\alpha \le \alpha. \tag{8.6}$$

Equation (8.6) shows BH is *conservative by the factor* $\pi_0 = G_0/G$. If only
20% of genes are truly null, BH at $\alpha = 0.05$ actually delivers
$\mathrm{FDR} \approx 0.01$ - you are leaving discoveries on the table, which
motivates Storey's adaptive version below.

![Benjamini-Hochberg](../figures/glossary/bh.png)

*The sorted p-values against their rank. BH rejects every p-value up to the last one under the line $j\alpha/G$, even if some before it are above the line.*

The adjusted [p-values](../terms/p-value.md) (what `p.adjust(method="BH")` returns) enforce monotonicity:

$$\tilde{p}_{(j)} = \min_{m \ge j}\left\{ \min\left( \frac{G}{m} p_{(m)},\ 1 \right) \right\}. \tag{8.7}$$

where $p_{(j)}$ is the $j$-th smallest p-value, $G$ the number of tests, $m$
runs over the ranks $j, j+1, \dots, G$, and $\tilde p_{(j)}$ the BH-adjusted
p-value. Taking the minimum over all larger ranks keeps adjusted p-values in the
same order as the raw ones.

**Benjamini-Yekutieli** is valid under *arbitrary* dependence, at the cost of a
harmonic-number penalty:

$$p_{(j)} \le \frac{j}{G \cdot H_G}\alpha, \qquad H_G = \sum_{m=1}^{G}\frac{1}{m} \approx \ln G + 0.5772. \tag{8.8}$$

where $H_G$ is the $G$-th harmonic number, $m$ the summation index, $\ln$ the
natural log and $0.5772$ Euler's constant. For $G = 20{,}000$,
$H_G \approx 10.5$ - a tenfold price. Use BY only when
negative dependence is genuinely plausible; for expression data, BH is the
standard and defensible choice.

**Storey's [q-value](../terms/q-value.md).** Estimate the null proportion from the flat part of the
p-value [histogram](../terms/histogram.md):

$$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \lambda \approx 0.5, \tag{8.9}$$

where $p_g$ is the p-value of feature $g$, $\#\{p_g > \lambda\}$ the number of
p-values above the cutoff $\lambda$ (lambda), $G$ the number of features, and
$\hat\pi_0$ the estimated fraction of true nulls.

Then the q-value of the $j$-th smallest p-value is

$$\hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}. \tag{8.10}$$

where $\lambda$ (lambda) is a cutoff above which almost all p-values are
assumed to come from nulls (null p-values are [uniform](../terms/uniform-distribution.md), so a fraction
$1 - \lambda$ of them land above $\lambda$), $\hat\pi_0$ the estimated fraction
of true nulls, $t$ a candidate p-value threshold, $\hat\pi_0 G t$ the expected
number of null p-values at or below $t$, $\#\{p_m \le t\}$ the number of
features with p-value at most $t$, and $\hat q$ the q-value.

The q-value of a feature is the minimum FDR at which that feature would be
called. It gains [power](../terms/power.md) exactly when $\pi_0 < 1$.

**Local FDR** is the per-feature [posterior](../terms/prior-and-posterior.md) null probability, the quantity you
actually want for a single gene:

$$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \tag{8.11}$$

where $z$ is a feature's [test statistic](../terms/test-statistic.md) on the z-scale, $f_0$ the density of
$z$ for null features (usually $\mathcal N(0,1)$), $f_1$ the density for
non-null features, $\pi_0$ the fraction of null features, and
$f = \pi_0 f_0 + (1-\pi_0)f_1$ the observed mixture. FDR is the
*average* of $\mathrm{fdr}$ over the rejection region - so a gene sitting just
past the threshold has a local fdr much worse than the nominal 0.05.

**[Independent filtering](../terms/weighted-bh-and-independent-filtering.md).** Removing features by a statistic $A$ that is
independent of the p-value *under the null* but correlated with power (e.g.
mean expression) increases discoveries without breaking FDR control. The
condition, for a filter that keeps features with $A_g > a$, is

$$\Pr\big(p_g \le t \;\big|\; A_g > a,\ H_{0g}\big) = t \quad \text{for every } t \in [0,1] \tag{8.11a}$$

where $H_{0g}$ says feature $g$ is null: the filter must leave null p-values
uniform. Then $\pi_0$ falls (the filter removes mostly low-power nulls) while
the nulls that remain still behave, so BH on the survivors finds more. Filtering by anything
outcome-dependent (a group-wise [fold change](../terms/fold-change-and-log-fold-change.md), a t-statistic) **invalidates**
everything downstream.

**Defining the family.** This is a scientific decision, not a software default.
If you test 20,000 genes x 8 cell types x 3 [contrasts](../terms/contrast.md), the number of hypotheses
is 480,000. Adjusting within each gene-list separately answers "among the genes
I called in this cell type and contrast, what fraction are wrong?" - a legitimate
but *different* claim from a global one. State which you mean.

## Decision rules

1. FDR (BH) for discovery screens; Holm for a handful of confirmatory claims.
2. Look at the p-value histogram (6.2) first. Adjusting a pathological histogram
   produces confident nonsense.
3. Filter only on outcome-independent statistics, and pre-specify the rule.
4. Rank the surviving list by [effect size](../terms/effect-size.md) and its interval, not by adjusted
   p-value. A gene with $q = 0.001$ and $\mathrm{LFC} = 0.05$ is precise and
   uninteresting.

## Why this topic matters

Learn to define the hypothesis family before choosing an adjustment. R provides Bonferroni, Holm, Hochberg, Hommel, Benjamini-Hochberg, and Benjamini-Yekutieli adjustments; BH and BY target false discovery rate, whereas family-wise procedures answer a stricter error-control question.[^10][^11]

### What it covers

- Per-comparison error, family-wise error rate, false discovery rate, and local false discovery rate.
- Bonferroni, Holm, Hochberg, Hommel, BH, and BY procedures.
- Adjusted p-values and q-values.
- Dependence among genes, [CpGs](../terms/cpg.md), proteins, taxa, or pathways.
- Independent filtering and covariate-assisted weighting.
- Hierarchical testing across genes, transcripts, cell types, and pathways.
- Multiple contrasts and omnibus-before-pairwise testing.
- Stage-wise testing and selective inference.
- Replicability across studies.
- Effect-size thresholds combined with error control.

### Data to practise on

- Genome-wide gene-level p-values.
- CpG-level methylation tests.
- Multiple cell types by multiple contrasts.
- Pathway-level [enrichment](../terms/gene-set-and-enrichment.md) results.
- [GWAS](../terms/gwas.md) variant-level tests.

### What you should be able to decide

- Define exactly which discoveries the FDR statement covers.
- Distinguish correction across genes from correction across all genes, cell types, and contrasts.
- Avoid filtering features using outcome information unless the inferential method accounts for it.
- Prioritize effect size and uncertainty after multiplicity correction.

## Sources

[^10]: [Adjust P-values for Multiple Comparisons](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/p.adjust.html)
[^11]: [Adjust P-values for Multiple Comparisons - R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)

- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Benjamini Y, Yekutieli D (2001). The control of the false discovery rate in multiple testing under dependency. *Annals of Statistics* 29(4):1165-1188. [doi](https://doi.org/10.1214/aos/1013699998)
- Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
- Cui X, Churchill GA (2003). Statistical tests for differential expression in cDNA microarray experiments. *Genome Biology* 4:210. [doi](https://doi.org/10.1186/gb-2003-4-4-210)
- Efron B, Tibshirani R, Storey JD, Tusher V (2001). Empirical Bayes analysis of a microarray experiment. *Journal of the American Statistical Association* 96(456):1151-1160. [doi](https://doi.org/10.1198/016214501753382129)
- Goeman JJ, Solari A (2014). Multiple hypothesis testing in genomics. *Statistics in Medicine* 33(11):1946-1978. [doi](https://doi.org/10.1002/sim.6082)
- Storey JD, Tibshirani R (2003). Statistical significance for genomewide studies. *PNAS* 100(16):9440-9445. [doi](https://doi.org/10.1073/pnas.1530509100)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 7: t-tests, rank tests, and permutation tests](topic-7-t-tests-rank-tests-and-permutation-tests.md) | Next: [Topic 47: Paired, ordered and many-group tests](topic-47-paired-ordered-and-many-group-tests.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
