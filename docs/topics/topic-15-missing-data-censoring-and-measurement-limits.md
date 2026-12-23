# Topic 15: Missing data, censoring, and measurement limits

**Notebook:** `15` [Python](../../statsPy/notebooks/core/15_missing_data_and_censoring.ipynb) | [R](../../statsR/notebooks/core/15_missing_data_and_censoring.Rmd), step 27 of 74 in the [reading order](../guide/reading-order.md).

## The question

A blank cell in a proteomics matrix could mean "below detection", "peptide not
identified this run", or "sample failed". These require different models, and
`na.rm = TRUE` assumes the most optimistic one.[^md1]

## Key equations

Let $\mathbf{Y} = (\mathbf{Y}_{\text{obs}}, \mathbf{Y}_{\text{mis}})$ and let
$\mathbf{M}$ be the missingness indicator matrix.

$$\textbf{MCAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) = \Pr(\mathbf{M}\mid\boldsymbol\psi). \tag{15.1}$$

$$\textbf{MAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) = \Pr(\mathbf{M}\mid\mathbf{Y}_{\text{obs}},\boldsymbol\psi). \tag{15.2}$$

$$\textbf{MNAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) \ \text{depends on } \mathbf{Y}_{\text{mis}}. \tag{15.3}$$

where $\mathbf{Y}_{\text{obs}}$ are the values we see, $\mathbf{Y}_{\text{mis}}$
the values that exist but are missing, $\mathbf{M}$ holds a 1 for every missing
entry and a 0 otherwise, and $\boldsymbol\psi$ (psi) are the parameters of the
process that causes missingness. In words: MCAR, missingness is unrelated to
any values; MAR, it depends only on values we can see; MNAR, it depends on the
missing values themselves (a protein is missing *because* its abundance is
low).

![Missingness mechanisms](../figures/topics/t15_missingness.png)

*The same 4,000 values under three mechanisms. Under MCAR the observed values look like all values; under MAR and MNAR the observed mean is biased, and under MNAR nothing in the observed data reveals by how much.*

Under MCAR, complete-case analysis is unbiased but wasteful. Under MAR, it is
[biased](../terms/bias.md) in general, but likelihood-based methods and multiple imputation that
*condition on the variables driving missingness* are valid. Under MNAR, **no
method is valid without an untestable assumption** - you can only do sensitivity
analysis. Critically, **MAR vs MNAR cannot be distinguished from the observed
data**; it is an assumption you argue for, not test.

**Multiple imputation and Rubin's rules.** Generate $M$ completed datasets,
analyse each, then combine:

$$\bar{Q} = \frac{1}{M}\sum_{m=1}^{M} \hat{Q}_m \qquad \text{(pooled estimate)}, \tag{15.4}$$

$$\bar{U} = \frac{1}{M}\sum_m U_m \ \text{(within-imputation variance)}, \qquad
B = \frac{1}{M-1}\sum_m (\hat{Q}_m - \bar{Q})^2 \ \text{(between)}, \tag{15.5}$$

$$T = \bar{U} + \left(1 + \frac{1}{M}\right)B. \tag{15.6}$$

where $M$ is the number of imputed datasets, $m$ indexes them, $\hat Q_m$ the
estimate (for example a regression coefficient) from dataset $m$, $U_m$ its
squared [standard error](../terms/standard-error.md), $\bar Q$ and $\bar U$ their averages, $B$ the [variance](../terms/variance.md) of
the estimates across datasets (extra uncertainty caused by not knowing the
missing values), and $T$ the total variance, so $\sqrt{T}$ is the SE to report.

The $(1+1/M)B$ term in (15.6) is exactly what single imputation omits - which
is why single imputation gives standard errors that are too small and CIs that
undercover. The fraction of missing information is
$\gamma = (1+1/M)B / T$, and the pooled df is

$$\nu = (M-1)\left(1 + \frac{\bar{U}}{(1+1/M)B}\right)^2. \tag{15.7}$$

where $\nu$ (nu) is the [degrees of freedom](../terms/degrees-of-freedom.md) for the t reference distribution
of the pooled estimate: large when $B$ is small relative to $\bar U$ (the missing
values hardly matter), small when imputation dominates the uncertainty.

**The imputation model must be at least as rich as the analysis model**: it
must include the outcome, all [covariates](../terms/covariate.md), and any [interactions](../terms/interaction.md) or nonlinear
terms you will later fit. Omitting the outcome from the imputation model biases
associations toward zero.

**Left-censoring (limit of detection).** For proteomics/metabolomics, a value
below LOD $L$ is not missing - it is *known to be below $L$*. The correct
[likelihood](../terms/likelihood-and-maximum-likelihood.md) is a [censored](../terms/censoring.md) (Tobit) likelihood:

$$L(\mu,\sigma) = \prod_{i:\,y_i > L}\frac{1}{\sigma}\phi\!\left(\frac{y_i-\mu}{\sigma}\right)
\prod_{i:\,y_i \le L}\Phi\!\left(\frac{L-\mu}{\sigma}\right). \tag{15.8}$$

where $L$ is the limit of detection, $\phi$ (small phi) the [standard normal](../terms/standard-normal-and-z-score.md)
*density* and $\Phi$ (capital phi) the standard normal *cdf*. Each detected value
contributes the height of the normal curve at $y_i$; each undetected value
contributes the area of the curve below $L$, the probability of falling below
the limit.

Substituting $L/2$ or $L/\sqrt{2}$ is a crude approximation to (15.8). The SD it
gives can be too small or too large, depending on the true spread, which you do
not know (Module 15 shows both). Lubin et al. (2004) found that it can be biased
unless only 5-10% of the values are below the limit.[^lubin] The common proteomics practice of imputing
all missing values from a shifted low-abundance distribution (e.g.
`MinProb`/`QRILC`) assumes *all* missingness is censoring - which is false when
identification also fails stochastically. Lazar et al. (2016) advise matching the
method to the reason the value is missing:[^lazar] MNAR-style imputation for features missing systematically in one condition, MAR
imputation for sporadic gaps.

**Diagnostic for the mechanism.** Plot the per-feature missingness rate against
the observed mean abundance. A strong negative trend is evidence of
abundance-dependent (MNAR/censoring) missingness; a flat cloud suggests MAR.
This single plot should be in every proteomics QC report.

**Inverse-probability weighting.** Model the probability of being observed,
$\pi_i = \Pr(M_i = 0 \mid \mathbf{Z}_i)$, and weight complete cases by $1/\pi_i$:

$$\hat\theta_{\mathrm{IPW}} = \frac{\sum_i \frac{\mathbb{1}\{M_i=0\}}{\hat\pi_i} h(Y_i)}
{\sum_i \frac{\mathbb{1}\{M_i=0\}}{\hat\pi_i}}. \tag{15.9}$$

where $M_i = 0$ if unit $i$ is observed, $\mathbb{1}\{\cdot\}$ is 1 when the
condition inside holds and 0 otherwise, $\hat\pi_i$ the estimated chance that
unit $i$ is observed given covariates $\mathbf{Z}_i$, and $h(Y_i)$ the quantity
being averaged ($h(Y) = Y$ for a mean). A unit with $\hat\pi_i = 0.25$ stands in
for itself and three similar units that went missing.

Weights become unstable when $\hat\pi_i$ is near zero; Seaman and White
(2013) review how to truncate or stabilise them.[^seaman]

**Missingness in prediction pipelines.** Imputation is a *learned transformation*.
Fitting it on the full dataset before [cross-validation](../terms/cross-validation.md) leaks test information
into training and inflates apparent performance. It must go inside the fold
(Topic 31).

## Decision rules

1. Name the mechanism for each variable and justify it from how the assay works.
   The observed data cannot tell MAR from MNAR.[^sterne]
2. When you impute a predictor, put the outcome into the imputation model.
   Without it the link between the two is weakened.[^sterne]
3. Use at least 20 imputations. Five were once thought enough, but then the
   answer changes from one run to the next.[^sterne][^white]
4. Model detection limits as censoring (15.8), not as missingness.
5. Report a sensitivity analysis: how far from MAR must the truth be before
   the conclusion changes?[^sterne]

## Why this topic matters

Learn that deleting incomplete cases or automatically imputing a matrix can change the [estimand](../terms/estimand.md) and introduce bias. Current R missing-data guidance distinguishes exploration, likelihood-based methods, single and multiple imputation, weighting, data-specific methods, and application-specific approaches.[^14][^15]

### What it covers

- Missing completely at random, missing at random, and missing not at random.
- Structural missingness versus random missingness.
- Complete-case analysis and its assumptions.
- Single imputation versus multiple imputation.
- Predictive mean matching and chained equations.
- Likelihood-based handling of incomplete outcomes.
- Inverse-probability weighting.
- Sensitivity analysis for missing-not-at-random mechanisms.
- Left-censoring and limits of detection.
- Dropout in longitudinal studies.
- Missing proteomic intensities and the danger of assuming all missing values are low abundance.
- Missing assay blocks in multi-omics studies.

### Data to practise on

- Clinical covariates with sporadic missingness.
- Longitudinal cohorts with dropout.
- Proteomics/metabolomics intensities below detection.
- Multi-omics data with assays unavailable for some patients.

### What you should be able to decide

- Explain a plausible missingness mechanism for each variable.
- Decide whether imputation belongs inside each resampling fold for prediction.
- Separate missing-at-random assumptions from left-censoring assumptions.
- Perform sensitivity analyses rather than treating imputed values as observed truth.

## Sources

[^md1]: CRAN Task View: Missing Data. https://cran.r-project.org/view=MissingData
[^14]: [CRAN Task View: Missing Data - R Project](https://cran.r-project.org/view=MissingData) - Missing data are very frequently found in datasets. Base R provides a few options to handle them usi...
[^15]: [CRAN Task View: Missing Data - R Project](https://cran.r-project.org/web/views/MissingData.html)
[^lubin]: Lubin JH, et al. (2004). Epidemiologic evaluation of measurement data in the presence of detection limits. *Environmental Health Perspectives* 112(17):1691-1696. [doi](https://doi.org/10.1289/ehp.7199)
[^lazar]: Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
[^seaman]: Seaman SR, White IR (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research* 22(3):278-295. [doi](https://doi.org/10.1177/0962280210395740)
[^sterne]: Sterne JAC, et al. (2009). Multiple imputation for missing data in epidemiological and clinical research: potential and pitfalls. *BMJ* 338:b2393. [doi](https://doi.org/10.1136/bmj.b2393)
[^white]: White IR, Royston P, Wood AM (2011). Multiple imputation using chained equations: issues and guidance for practice. *Statistics in Medicine* 30(4):377-399. [doi](https://doi.org/10.1002/sim.4067)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 50: Time, rhythms and hidden states](topic-50-time-rhythms-and-hidden-states.md) | Next: [Topic 16: Matrix algebra for high-dimensional biology](topic-16-matrix-algebra-for-high-dimensional-biology.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
