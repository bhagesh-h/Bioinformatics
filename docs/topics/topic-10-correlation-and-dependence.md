# Topic 10: Correlation and dependence

**Notebook:** `10` [Python](../../statsPy/notebooks/core/10_correlation_and_dependence.ipynb) | [R](../../statsR/notebooks/core/10_correlation_and_dependence.Rmd), step 19 of 74 in the [reading order](../guide/reading-order.md).

## The question

Two measurements move together. On what scale, under what dependence structure,
and does "together" mean linear, monotone, or merely non-independent?

## Key equations

**[Covariance](../terms/covariance.md) and Pearson [correlation](../terms/correlation.md).**

$$\operatorname{Cov}(X,Y) = \mathbb{E}\big[(X-\mu_X)(Y-\mu_Y)\big], \qquad
\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y} \in [-1,1]. \tag{10.1}$$

where $\mu_X, \mu_Y$ are the means, $\sigma_X, \sigma_Y$ the SDs,
$\operatorname{Cov}(X,Y)$ the covariance (the average product of deviations:
positive when $X$ and $Y$ tend to be above their means together), and $\rho$
(rho) the correlation, the covariance rescaled to lie between $-1$ and $1$.

$$\hat\rho = r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}
{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}. \tag{10.2}$$

$r$ measures **linear** association only. $r = 0$ does not imply [independence](../terms/independence-of-observations.md)
($Y = X^2$ with symmetric $X$ gives $r = 0$), and $r$ is not invariant to
monotone transformation - $r(\log x, \log y) \ne r(x,y)$. Since log
transformation is ubiquitous in omics, always state the scale.

**Fisher's z-transform** makes the [sampling distribution](../terms/sampling-distribution.md) approximately normal
with a [variance](../terms/variance.md) that does not depend on $\rho$:

$$z = \operatorname{artanh}(r) = \tfrac12\ln\frac{1+r}{1-r},
\qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right). \tag{10.3}$$

Build the CI for $z$ using $\pm z_{1-\alpha/2}/\sqrt{n-3}$ and map back with
$r = \tanh(z)$. Never build a symmetric interval on $r$ directly - the interval
would escape $[-1,1]$.

**[Spearman](../terms/rank-correlation.md)** is Pearson on ranks; **Kendall's** $\tau$ counts concordant ($C$)
minus discordant ($D$) pairs:

$$\tau = \frac{C - D}{\binom{n}{2}}, \qquad
\operatorname{Var}_0(\tau) = \frac{2(2n+5)}{9n(n-1)}. \tag{10.4}$$

$\tau$ has a direct probabilistic reading:
$\tau = \Pr(\text{concordant}) - \Pr(\text{discordant})$. It handles ties better
than Spearman and is preferable for small $n$ and ordinal data.

**[Partial correlation](../terms/precision-matrix-and-partial-correlation.md)**: association after linearly removing $Z$:

$$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}. \tag{10.5}$$

The multivariate generalisation is the **precision matrix**
$\boldsymbol\Omega = \boldsymbol\Sigma^{-1}$:

$$r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}. \tag{10.6}$$

Equation (10.6) is the basis of [Gaussian](../terms/normal-distribution.md) graphical models (Topic 30): a zero in
the *precision* matrix means conditional independence, whereas a zero in the
covariance matrix means marginal independence. These are very different claims.

**Simpson's paradox and repeated measures.** Pooling correlated observations
from the same donors can *reverse* the sign of an association. The
repeated-measures correlation removes between-subject variation by fitting a
common within-subject slope:

$$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}}
\quad \text{from } \ y \sim x + \text{factor(subject)}. \tag{10.7}$$

where $r_{rm}$ is the repeated-measures correlation, $\hat\beta$ the common
within-subject slope of $y$ on $x$, $SS_{\text{model}}$ the sum of squares
explained by $x$ after the subject means are removed, and $SS_{\text{error}}$
the [residual](../terms/residual.md) sum of squares.

**Correlation is not agreement.** Two assays can correlate at $r = 0.99$ and
disagree by a constant factor of two. Use Bland-Altman limits of agreement on
the differences $d_i = y_{1i} - y_{2i}$:

$$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \tag{10.8}$$

and Lin's concordance correlation coefficient, which penalises both scatter and
systematic shift:

$$\rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}. \tag{10.9}$$

where $\sigma_{XY}$ is the covariance of the two assays, $\sigma_X^2$ and
$\sigma_Y^2$ their variances, and $\mu_X$, $\mu_Y$ their means; the extra
$(\mu_X - \mu_Y)^2$ in the denominator penalises a systematic [offset](../terms/offset.md).

![Correlation traps](../figures/topics/t10_correlation_traps.png)

*Anscombe's four data sets share $r = 0.82$ and the same fitted line. Right: two assays correlate at $r = 0.98$ yet one reads twice the other; the Bland-Altman plot of differences shows it at once.*

Note $\rho_c = \rho$ only when means and variances match exactly; otherwise
$\rho_c < \rho$.

**Spurious correlation from closure.** For [compositional data](../terms/compositional-data.md), apply
$\log$-ratios (Topic 26) before correlating. As a concrete demonstration: draw
three *independent* absolute abundances and close them to proportions; the
resulting proportions show strong negative correlations that were not present in
the absolute data. Equation (2.7) guarantees it.

**Correlation under multiplicity.** A $G \times G$ correlation matrix contains
$G(G-1)/2$ tests. For $G = 1000$ that is 499,500 hypotheses; at $\alpha = 0.05$
you expect ~25,000 false positives. Co-expression networks built from unadjusted
correlations are mostly noise. [Shrinkage](../terms/shrinkage-and-empirical-bayes.md) [estimators](../terms/estimator.md) (Ledoit-Wolf) stabilise the
matrix:

$$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}, \tag{10.10}$$

with $\mathbf{T}$ a structured target (e.g. $\bar{s}^2\mathbf{I}$) and $\lambda$
chosen to minimise expected squared error. This is essential when $G > n$, where
$\mathbf{S}$ is singular and $\mathbf{S}^{-1}$ in (10.6) does not exist.

**Comparing two correlations.** For correlations $r_1$ and $r_2$ from
independent groups of sizes $n_1$ and $n_2$,

$$z = \frac{\operatorname{atanh}(r_1) - \operatorname{atanh}(r_2)}{\sqrt{c/(n_1 - 3) + c/(n_2 - 3)}}. \tag{10.11}$$

where $c = 1$ for Pearson correlations and $c \approx 1.06$ for Spearman
correlations (Fieller, Hartley and Pearson). A difference in $r$ can arise
from a difference in the spread of $x$ alone; compare slopes (an [interaction](../terms/interaction.md),
Topic 12) to compare effects.

**Biweight midcorrelation.** With $u_i = (x_i - \operatorname{med} x)/(9\,\operatorname{MAD}_{\text{raw}}(x))$
and weights $w_i = (1 - u_i^2)^2\,\mathbb 1(|u_i| < 1)$,

$$\text{bicor}(x, y) = \frac{\sum_i \tilde x_i \tilde y_i}{\sqrt{\sum_i \tilde x_i^2 \sum_i \tilde y_i^2}}, \qquad \tilde x_i = (x_i - \operatorname{med} x)\,w_i. \tag{10.12}$$

where $\tilde y_i$ is defined from $y$ in the same way and
$\operatorname{MAD}_{\text{raw}}$ is the unscaled median absolute deviation.
Points beyond 9 MADs get weight 0, so single extreme samples do not drive
it (used by WGCNA).

## Decision rules

1. Pearson for linear association on a justified scale; Spearman/Kendall for
   monotone association or ordinal data; distance correlation when you need to
   detect any dependence.
2. Handle donor structure explicitly - (10.7) or a [mixed model](../terms/mixed-model.md) - before
   interpreting a correlation across repeated measurements.
3. Use Fisher's $z$ (10.3) for intervals and tests.
4. For method comparison, report (10.8)-(10.9), not $r$.
5. Apply log-ratio transformation before correlating compositions.

## Why this topic matters

Learn correlation as a scale-specific summary of association, not evidence of causation or agreement. High-dimensional bioinformatics adds dependence among features, repeated observations, compositional constraints, and strong sensitivity to preprocessing.

### What it covers

- Covariance and correlation matrices.
- Pearson, Spearman, and Kendall correlation.
- Linear versus monotonic association.
- Partial correlation and conditional association.
- Robust and biweight correlations.
- Distance correlation and nonlinear dependence.
- Correlation uncertainty, testing, and multiplicity.
- [Outliers](../terms/outlier.md), restricted ranges, mixtures, and Simpson's paradox.
- Repeated-measures correlation and donor dependence.
- Agreement versus correlation: Bland-Altman thinking and concordance measures.
- Gene co-expression networks and correlation shrinkage.
- Spurious correlation in compositional data.

### Data to practise on

- Paired expression and protein abundance measurements.
- Technical replicates for agreement analysis.
- Longitudinal biomarkers within individuals.
- Gene-expression matrices for co-expression.
- Microbiome relative abundances to demonstrate compositional artefacts.

### What you should be able to decide

- Choose Pearson for an approximately linear relationship or a rank method for monotonic association and robustness.
- Account for repeated observations from the same donor.
- Avoid calling high correlation proof of assay agreement, mechanism, or causality.
- Decide whether adjustment for [covariates](../terms/covariate.md) answers the intended question.

## Sources

- Bakdash JZ, Marusich LR (2017). Repeated measures correlation. *Frontiers in Psychology* 8:456. [doi](https://doi.org/10.3389/fpsyg.2017.00456)
- Bonett DG, Wright TA (2000). Sample size requirements for estimating Pearson, Kendall and Spearman correlations. *Psychometrika* 65(1):23-28. [doi](https://doi.org/10.1007/BF02294183)
- de la Fuente A, Bing N, Hoeschele I, Mendes P (2004). Discovery of meaningful associations in genomic data using partial correlation coefficients. *Bioinformatics* 20(18):3565-3574. [doi](https://doi.org/10.1093/bioinformatics/bth445)
- Giavarina D (2015). Understanding Bland Altman analysis. *Biochemia Medica* 25(2):141-151. [doi](https://doi.org/10.11613/BM.2015.015)
- Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
- Langfelder P, Horvath S (2012). Fast R functions for robust correlations and hierarchical clustering. *Journal of Statistical Software* 46(11):1-17. [doi](https://doi.org/10.18637/jss.v046.i11)
- Lin LI (1989). A concordance correlation coefficient to evaluate reproducibility. *Biometrics* 45(1):255-268. [doi](https://doi.org/10.2307/2532051)
- Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
- Schafer J, Strimmer K (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. *Statistical Applications in Genetics and Molecular Biology* 4(1):32. [doi](https://doi.org/10.2202/1544-6115.1175)
- Schober P, Boer C, Schwarte LA (2018). Correlation coefficients: appropriate use and interpretation. *Anesthesia and Analgesia* 126(5):1763-1768. [doi](https://doi.org/10.1213/ANE.0000000000002864)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 9: Power, sample size, and design optimisation](topic-9-power-sample-size-and-design-optimisation.md) | Next: [Topic 11: Linear regression as the core framework](topic-11-linear-regression-as-the-core-framework.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
