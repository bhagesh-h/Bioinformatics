# Topic 34: Model diagnostics and sensitivity analysis

**Notebook:** `34` [Python](../../statsPy/notebooks/core/34_diagnostics_and_reproducibility.ipynb) | [R](../../statsR/notebooks/core/34_diagnostics_and_reproducibility.Rmd), step 39 of 74 in the [reading order](../guide/reading-order.md).

## The question

Would this conclusion survive a different reasonable analyst making different
reasonable choices?

## Key equations

**[Residual](../terms/residual.md) diagnostics by model family.**

| Model | Residual to plot | Looks wrong when |
|---|---|---|
| Linear | Standardised $r_i$ (11.10) vs fitted | Curvature, funnel shape |
| [GLM](../terms/generalised-linear-model.md) | [Deviance](../terms/deviance.md) or [randomised](../terms/randomisation.md) [quantile](../terms/quantile.md) residuals | Trend, [overdispersion](../terms/overdispersion.md) |
| Mixed | Conditional and marginal residuals, per level | Structure within cluster |
| Cox | Scaled Schoenfeld (28.11), martingale, deviance | Time trend in $\beta$ |
| Count omics | Mean-variance (3.6), [dispersion](../terms/dispersion.md) plot | Trend not captured |

**[Randomised quantile residuals](../terms/randomised-quantile-residual.md)** deserve a special mention because they solve
the awkwardness of discrete-outcome residuals:

$$r_i = \Phi^{-1}\big(u_i\big), \quad
u_i \sim \mathrm{Uniform}\big(F(y_i - 1;\hat\theta),\ F(y_i;\hat\theta)\big). \tag{34.1}$$

where $y_i$ is an observed count, $F(\cdot;\hat\theta)$ the fitted model's cdf,
$u_i$ a random number drawn uniformly between the cdf just below $y_i$ and at
$y_i$ (this spreads the probability step of a discrete count over an interval),
$\Phi^{-1}$ the [standard normal](../terms/standard-normal-and-z-score.md) quantile function, and $r_i$ the randomised
quantile residual.

![Randomised quantile residuals](../figures/topics/t34_rqr.png)

*Left: raw residuals of counts fall on bands and are hard to judge. Middle: randomised quantile residuals from a correct model lie on the diagonal. Right: the same residuals reveal a Poisson model fitted to overdispersed data.*

Under a correct model these are exactly $\mathcal{N}(0,1)$, so a Q-Q plot is
interpretable[^feng] even for [Poisson](../terms/poisson-distribution.md)/[NB](../terms/negative-binomial-distribution.md)/[binomial](../terms/binomial-distribution.md) outcomes - where raw residuals form
useless discrete bands.

**Influence.** [Cook's distance](../terms/leverage-and-cooks-distance.md) (11.11); for GLM/Cox use `dfbeta`:

$$\mathrm{dfbeta}_{ik} = \hat\beta_k - \hat\beta_k^{(-i)}. \tag{34.2}$$

where $\hat\beta_k$ is coefficient $k$ fitted on all data and
$\hat\beta_k^{(-i)}$ the same coefficient fitted without observation $i$.

For omics, the analogous question is **leave-one-sample-out** and
**leave-one-batch-out**: refit the whole pipeline $n$ times and record how the
result list changes. If dropping one sample removes 40% of your discoveries,
report that with the main result. Large studies are not safe either: results of
several influential economics papers could be overturned by removing less than 1% of
the sample.[^broderick]

**Specification curve / multiverse analysis.** When 70 teams analysed the same brain
images, no two chose the same workflow, and the conclusions differed.[^botvinik]
So enumerate the defensible analytic
choices - [normalisation](../terms/normalisation.md) $\times$ filtering $\times$ [covariate](../terms/covariate.md) set $\times$
transformation $\times$ test - fit all $S$ combinations, and plot the estimate
and interval for each, ordered by magnitude:

$$\big\{\hat\theta_s, \mathrm{CI}_s\big\}_{s=1}^{S}, \qquad
S = \prod_{c} (\text{options in choice } c). \tag{34.3}$$

where $s$ indexes specifications, $\hat\theta_s$ and $\mathrm{CI}_s$ are the
estimate and interval from specification $s$, $c$ runs over the analysis
choices, and $S$ the total number of specifications (2 normalisations
$\times$ 3 filters $\times$ 2 covariate sets $\times$ 2 transforms $\times$
2 tests gives $S = 48$).

Then ask: is the sign stable across the curve? What fraction of specifications
give $p<0.05$? Which single choice moves the result most? A conclusion that
holds in 5 of 48 specifications is a specification-dependent conclusion, and
saying so is a scientific finding. The idea of running every reasonable analysis
is from Steegen et al. (2016);[^steegen] the sorted plot is the specification
curve of Simonsohn et al. (2020).[^simonsohn]

**Negative and positive controls.** Run the exact pipeline on:
- permuted outcome labels - should produce a flat [p-value](../terms/p-value.md) [histogram](../terms/histogram.md) and
  near-zero discoveries. If not, the pipeline is broken (for example [leakage](../terms/data-leakage.md),
  ignored extra variation or an unmodelled dependence). In large human RNA-seq data
  this check showed [false discovery rates](../terms/false-discovery-rate.md) above 20% for DESeq2 and edgeR at a
  target of 5%;[^li]
- a known-true positive (sex genes with sex, a [spike-in](../terms/spike-in-normalisation.md), a known treatment
  effect) - should be recovered.

In observational studies an outcome that the exposure cannot change is a negative
control too. If it seems to change, there is [bias](../terms/bias.md).[^lipsitch]

**Simulation-based calibration** for any complex pipeline: simulate data from the
assumed model with known parameters, run the analysis, and verify that nominal
95% intervals cover in about 95% of replicates and that the false-positive rate
is at its nominal level. Report the [Monte Carlo](../terms/monte-carlo-simulation.md) error with it.[^morris]

## Decision rules

1. Diagnose every model you report, using residuals appropriate to its family.
2. Run leave-one-sample-out and leave-one-batch-out for any small-$n$ omics
   result.
3. Pre-register or at least pre-specify the primary analysis; report the
   multiverse around it.
4. Always run the permuted-label negative control.

## Why this topic matters

Learn to challenge every important conclusion with diagnostics and alternative reasonable specifications. A statistically sophisticated model is not trustworthy if it depends on one undocumented filtering rule, one [outlier](../terms/outlier.md), or one batch-correction setting.

### What it covers

- Residual, leverage, influence, and calibration diagnostics.
- Distributional and mean-variance checks.
- Alternative transformations and [link functions](../terms/link-function.md).
- Robust [standard errors](../terms/standard-error.md) and robust regression.
- Leave-one-sample and leave-one-batch analyses.
- Alternative covariate sets based on causal reasoning.
- Alternative normalization and filtering rules.
- Sensitivity to cell-type labels and cluster resolutions.
- Negative controls and falsification outcomes.
- Multiverse and specification-curve reasoning.
- Replication in independent datasets.

### Data to practise on

- Any completed differential or regression analysis.
- Multi-batch datasets.
- Small cohorts with influential samples.
- Analyses involving inferred cell types or latent factors.

### What you should be able to decide

- Identify which conclusions are stable and which are specification-dependent.
- Distinguish a diagnostic warning from a cosmetic imperfection.
- Report sensitivity findings as part of the scientific result.

## Sources

[^steegen]: Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W (2016). Increasing transparency through a multiverse analysis. *Perspectives on Psychological Science* 11(5):702-712. [doi](https://doi.org/10.1177/1745691616658637)
[^simonsohn]: Simonsohn U, Simmons JP, Nelson LD (2020). Specification curve analysis. *Nature Human Behaviour* 4:1208-1214. [doi](https://doi.org/10.1038/s41562-020-0912-z)
[^feng]: Feng C, Li L, Sadeghpour A (2020). A comparison of residual diagnosis tools for diagnosing regression models for count data. *BMC Medical Research Methodology* 20:175. [doi](https://doi.org/10.1186/s12874-020-01055-2)
[^broderick]: Broderick T, Giordano R, Meager R (2023). An automatic finite-sample robustness metric: when can dropping a little data make a big difference? arXiv:2011.14999. [doi](https://doi.org/10.48550/arXiv.2011.14999)
[^botvinik]: Botvinik-Nezer R, et al. (2020). Variability in the analysis of a single neuroimaging dataset by many teams. *Nature* 582:84-88. [doi](https://doi.org/10.1038/s41586-020-2314-9)
[^li]: Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
[^lipsitch]: Lipsitch M, Tchetgen Tchetgen E, Cohen T (2010). Negative controls: a tool for detecting confounding and bias in observational studies. *Epidemiology* 21(3):383-388. [doi](https://doi.org/10.1097/EDE.0b013e3181d61eeb)
[^morris]: Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 33: Bayesian reasoning and hierarchical shrinkage](topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md) | Next: [Topic 35: Reproducible statistical workflows](topic-35-reproducible-statistical-workflows.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
