# Topic 14: Mixed, multilevel, and repeated-measures models

**Notebook:** `14` [Python](../../statsPy/notebooks/core/14_mixed_models.ipynb) | [R](../../statsR/notebooks/core/14_mixed_models.Rmd), step 24 of 74 in the [reading order](../guide/reading-order.md).

## The question

Observations cluster - cells in donors, visits in patients, samples in centres,
mice in litters. How do we get [standard errors](../terms/standard-error.md) that reflect the real number of
independent units (1.5)?

## Model

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{Z}\mathbf{b} + \boldsymbol\varepsilon,
\qquad \mathbf{b}\sim\mathcal{N}(\mathbf{0},\mathbf{G}),\quad
\boldsymbol\varepsilon\sim\mathcal{N}(\mathbf{0},\mathbf{R}), \quad \mathbf{b}\perp\boldsymbol\varepsilon. \tag{14.1}$$

where $\mathbf{X}$ holds the fixed-effect [covariates](../terms/covariate.md) and $\boldsymbol\beta$ their
coefficients (the population-level question), $\mathbf{Z}$ the random-effect
design (which cluster each row belongs to), $\mathbf{b}$ the [random effects](../terms/fixed-and-random-effects.md) (one
deviation per cluster, for example per donor), $\mathbf{G}$ their [covariance](../terms/covariance.md)
matrix, $\mathbf{R}$ the covariance matrix of the [residual](../terms/residual.md) errors
$\boldsymbol\varepsilon$, and $\perp$ "independent of".

![Random intercepts](../figures/glossary/mixed_model.png)

*Each mouse has its own baseline $b_i$ around the population line; the mixed model estimates both the line and how much the baselines vary.*

## Key equations

**Marginal covariance**: the whole point of the model:

$$\operatorname{Var}(\mathbf{y}) = \mathbf{V} = \mathbf{Z}\mathbf{G}\mathbf{Z}^\top + \mathbf{R}. \tag{14.2}$$

where $\mathbf{V}$ is the covariance matrix of all observations, made of the
random-effect part $\mathbf{Z}\mathbf{G}\mathbf{Z}^\top$ (observations sharing a
cluster share its random effect) and the residual part $\mathbf{R}$.

For a random intercept with $\mathbf{G} = \sigma_b^2\mathbf{I}$ and
$\mathbf{R} = \sigma_e^2\mathbf{I}$, $\mathbf{V}$ is block-diagonal:
within a cluster every pair of observations has covariance $\sigma_b^2$, hence
[correlation](../terms/correlation.md)

$$\mathrm{ICC} = \rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \tag{14.3}$$

where $\sigma_b^2$ is the between-cluster (for example between-donor)
[variance](../terms/variance.md) and $\sigma_e^2$ the within-cluster variance.

This is exactly (1.7). A [mixed model](../terms/mixed-model.md) is the formal machinery that turns (1.5)
into correct standard errors automatically.

**Estimation.** Given $\mathbf{V}$, the fixed effects are generalised least
squares:

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{y},
\qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{X})^{-1}. \tag{14.4}$$

Variance components are estimated by **REML**, which maximises the [likelihood](../terms/likelihood-and-maximum-likelihood.md) of
error contrasts $\mathbf{A}^\top\mathbf{y}$ with $\mathbf{A}^\top\mathbf{X}=\mathbf{0}$,
removing the downward [bias](../terms/bias.md) that ML has for variance parameters (the same
$n$ vs $n-1$ issue as (5.2), generalised). **Consequence:** REML fits with
*different fixed effects* are not comparable by likelihood ratio. Refit with ML
before doing an LRT on fixed effects.

**Partial pooling and BLUPs.** The predicted random effect is

$$\hat{\mathbf{b}} = \mathbf{G}\mathbf{Z}^\top\mathbf{V}^{-1}(\mathbf{y}-\mathbf{X}\hat{\boldsymbol\beta}), \tag{14.5}$$

which for a simple random intercept with $n_j$ observations in cluster $j$
reduces to a shrinkage-weighted deviation:

$$\hat{b}_j = \underbrace{\frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}}_{\text{shrinkage factor } \lambda_j}\;
\big(\bar{y}_j - \mathbf{x}_j^\top\hat{\boldsymbol\beta}\big). \tag{14.6}$$

where $\hat b_j$ is the predicted random effect of cluster $j$, $\bar y_j$ its
raw mean, $\mathbf{x}_j^\top\hat{\boldsymbol\beta}$ the mean the fixed effects
predict for it, and $\lambda_j$ (lambda), between 0 and 1, the fraction of the
raw deviation that is kept: close to 1 when $n_j$ is large or $\sigma_e^2$ small,
close to 0 when the cluster has little data.

![Partial pooling](../figures/topics/t14_partial_pooling.png)

*Arrows go from each cluster's raw mean to its partially pooled estimate (14.6): clusters with few observations move a lot, clusters with many barely move.*

Small clusters ($n_j$ small) are [shrunk](../terms/shrinkage-and-empirical-bayes.md) hard toward the population mean; large
clusters are trusted. This is empirical Bayes (Topic 33) in disguise, and it is
exactly the mechanism by which `limma` borrows strength across genes.

**[Degrees of freedom](../terms/degrees-of-freedom.md).** The null distribution of a fixed-effect t-statistic is
not exactly $t$ with any integer df. Two corrections matter:

- **Satterthwaite:** matches moments of the estimated variance,

  $$\nu \approx \frac{2\,\big[\widehat{\operatorname{Var}}(\hat\beta_j)\big]^2}{\operatorname{Var}\big[\widehat{\operatorname{Var}}(\hat\beta_j)\big]} \tag{14.6a}$$

  where the numerator is the squared estimated variance of the coefficient and
  the denominator how much that variance estimate itself would vary between
  experiments. A variance estimated from 3 donors varies a lot, so $\nu$ is
  small and the t reference distribution has heavy tails.
- **Kenward-Roger:** additionally inflates $\operatorname{Var}(\hat{\boldsymbol\beta})$
  to account for estimating $\mathbf{V}$; the better choice for small,
  unbalanced designs.

Without a correction, [p-values](../terms/p-value.md) from GLMM/LMM software using a $z$
approximation are **anticonservative with few clusters**: they fall below 0.05
too often. Luke (2017) showed this by simulation for the $z$ approximation and
the likelihood ratio test, and found that REML with Kenward-Roger or
Satterthwaite degrees of freedom stays close to 5%.[^luke][^kenward] Rule of thumb: with
fewer than ~8 clusters per arm, a random-effect variance is poorly estimated;
consider a fixed-effect blocking factor instead.

**Subject-specific vs population-average.** In a GLMM with a nonlinear link, the
conditional (subject-specific) coefficient is **not** the marginal
(population-average) coefficient. For a logistic random-intercept model:

$$\beta^{\text{marginal}} \approx \frac{\beta^{\text{conditional}}}
{\sqrt{1 + 0.346\,\sigma_b^2}}. \tag{14.7}$$

where $\beta^{\text{conditional}}$ is the log [odds ratio](../terms/logistic-regression-and-odds-ratio.md) for a given cluster,
$\beta^{\text{marginal}}$ the log odds ratio averaged over the population, and
$\sigma_b^2$ the random-intercept variance; $0.346 = (16\sqrt3/15\pi)^2$ comes
from approximating the logistic curve by a normal cdf.

GEE estimates the marginal effect directly; GLMM estimates the conditional one.
Say which you mean. (For identity and log links the two coincide, which is why
this trap is invisible in linear and [Poisson](../terms/poisson-distribution.md) models.)

**GEE.** Specify only the mean and a *working* correlation $\mathbf{R}(\alpha)$;
the sandwich [estimator](../terms/estimator.md) (5.14, cluster version) gives valid SEs even if the
working correlation is wrong:

$$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \mathbf{A}^{-1}
\left(\sum_{j=1}^{J}\mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{e}_j\mathbf{e}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j\right)\mathbf{A}^{-1}. \tag{14.8}$$

where $J$ is the number of clusters, $\boldsymbol\mu_j$ the fitted means of
cluster $j$, $\mathbf{D}_j = \partial\boldsymbol\mu_j / \partial\boldsymbol\beta$
their derivatives with respect to the coefficients, $\mathbf{V}_j$ the working
covariance of cluster $j$, $\mathbf{e}_j = \mathbf{y}_j - \boldsymbol\mu_j$ its
residuals, and $\mathbf{A} = \sum_j \mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j$.
The outer $\mathbf{A}^{-1}$ terms are the "bread" (the model-based variance);
the middle sum, the "meat", replaces the assumed covariance by the observed
residual products $\mathbf{e}_j\mathbf{e}_j^\top$.

This robustness requires **many clusters** ($J \ge 40$ is the usual guidance; with 10 to 40 subjects Mancl and DeRouen
(2001) saw the robust test reject up to 2 to 3 times too often[^mancl]);
with 6 donors the sandwich is badly biased and a mixed model is safer.

**Singular fits.** When $\hat\sigma_b^2 \to 0$ the fit is on the boundary. This
usually means: too few clusters, an over-specified random-effects structure
(random slopes you cannot identify), or genuinely negligible clustering.
Simplify the random structure; do not simply ignore the warning.

Note also that testing $H_0:\sigma_b^2=0$ puts the null on the boundary of the
parameter space, so the LRT statistic is **not** $\chi^2_1$ but a 50:50 mixture
$\tfrac12\chi^2_0 + \tfrac12\chi^2_1$; using $\chi^2_1$ makes the test
conservative by a factor of two in the p-value.

**The [pseudobulk](../terms/pseudobulk.md) alternative.** For balanced designs, aggregating within cluster
and analysing the $J$ cluster-level summaries is simple, robust and often has
*identical* [power](../terms/power.md) to the mixed model. This is why pseudobulk aggregation is the
recommended default for multi-sample single-cell differential
expression.[^sc1][^sc2][^sc3]

## Decision rules

1. Enumerate every level of clustering before modelling. The random effects are
   determined by the design, not by model fit.
2. Fixed blocking effects when clusters are few and you only want to adjust;
   random effects when clusters are many, are a sample from a population, or you
   want to predict cluster values.
3. Use Satterthwaite/Kenward-Roger df, and never trust $z$-based GLMM p-values
   with few clusters.
4. When in doubt with a simple design, aggregate to the cluster level - it is
   transparent and nearly always valid.
5. When the effect of interest changes within a unit (time, or a treatment that
   every patient receives), give it a random slope. With a random intercept
   only, too many false effects appear.[^barr]
6. For repeated measures with a simple question, reduce each patient to one
   number first (a mean, a slope, a peak) and compare those.[^matthews]

## Why this topic matters

Model dependence created by donors, batches, centres, families, plates, repeated visits, and nested cells. Current R resources cover mixed models for [Gaussian](../terms/normal-distribution.md), count, survival, ordinal, [zero-inflated](../terms/zero-inflation.md), hurdle, and [censored](../terms/censoring.md) outcomes.[^12][^13]

### What it covers

- Fixed effects, random effects, variance components, and partial pooling.
- Random intercepts and random slopes.
- Nested and crossed random effects.
- Repeated measurements and covariance structures.
- Subject-specific versus population-average effects.
- Linear and generalized linear mixed models.
- Marginal models and generalized estimating equations.
- [Intraclass correlation](../terms/intraclass-correlation.md).
- Singular fits, boundary estimates, and convergence.
- Degrees-of-freedom approximations and [likelihood-ratio tests](../terms/wald-and-likelihood-ratio-tests.md).
- Cluster-robust standard errors.
- Feature-wise mixed models and computational trade-offs.

### Data to practise on

- Repeated biomarker measurements by patient.
- Cells nested within samples and donors.
- Multi-centre omics with centre and batch structure.
- Family-based genetic data.
- Multiple tissues from the same individual.

### What you should be able to decide

- Identify every level of clustering before fitting the model.
- Choose between aggregation, random effects, fixed blocking effects, and marginal models.
- Avoid interpreting thousands of cells as thousands of biological replicates.

## Sources

[^sc1]: Crowell HL, et al. (2020). muscat detects subpopulation-specific state transitions from multi-sample multi-condition scRNA-seq data. *Nature Communications* 11:6077.
[^sc2]: Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692.
[^sc3]: Bioconductor. *Differential state analysis with muscat.* https://bioconductor.org/packages/muscat
[^12]: [CRAN Task View: Mixed, Multilevel, and Hierarchical Models ...](https://cran.r-project.org/web/views/MixedModels.html)
[^13]: [CRAN Task View: Mixed, Multilevel, and Hierarchical Models in R](https://cran.r-project.org/view=MixedModels) - Mixed (or mixed-effect) models are a broad class of statistical models used to analyze data where ob...
[^luke]: Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
[^kenward]: Kenward MG, Roger JH (1997). Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 53(3):983-997. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9333350/)
[^mancl]: Mancl LA, DeRouen TA (2001). A covariance estimator for GEE with improved small-sample properties. *Biometrics* 57(1):126-134. [doi](https://doi.org/10.1111/j.0006-341x.2001.00126.x)
[^barr]: Barr DJ, Levy R, Scheepers C, Tily HJ (2013). Random effects structure for confirmatory hypothesis testing: keep it maximal. *Journal of Memory and Language* 68(3):255-278. [doi](https://doi.org/10.1016/j.jml.2012.11.001)
[^matthews]: Matthews JNS, Altman DG, Campbell MJ, Royston P (1990). Analysis of serial measurements in medical research. *BMJ* 300:230-235. [doi](https://doi.org/10.1136/bmj.300.6719.230)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 48: Choosing a model, and ordered outcomes](topic-48-choosing-a-model-and-ordered-outcomes.md) | Next: [Topic 49: Curves, qPCR and derived quantities](topic-49-curves-qpcr-and-derived-quantities.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
