# Topic 1: Statistical thinking for biological experiments

**Notebook:** `01` [Python](../../statsPy/notebooks/core/01_study_design_and_estimands.ipynb) | [R](../../statsR/notebooks/core/01_study_design_and_estimands.Rmd), step 9 of 74 in the [reading order](../guide/reading-order.md).

## The question

Before any formula: *what number, defined on what population, would answer the
biological question if we could measure everyone?* That number is the
**[estimand](../terms/estimand.md)**. Everything else - [estimator](../terms/estimator.md), [standard error](../terms/standard-error.md), [p-value](../terms/p-value.md) - is
machinery for approximating it from a finite, noisy sample.

## Model

Let the population be a probability distribution $P$ over units. A study draws
$n$ units. For unit $i$ we observe an outcome $Y_i$, an exposure or treatment
$A_i \in \{0,1\}$, and [covariates](../terms/covariate.md) $\mathbf{Z}_i$.

Under the **potential-outcomes** notation, $Y_i(1)$ and $Y_i(0)$ are the
outcomes unit $i$ *would* show under treatment and control. Only one is ever
observed - the **fundamental problem of causal inference**:

$$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0). \tag{1.1}$$

where $Y_i$ is what we actually record for unit $i$. When $A_i = 1$ the
formula keeps $Y_i(1)$ and drops $Y_i(0)$; when $A_i = 0$ it does the opposite.
The other potential outcome, the *counterfactual*, is never seen, so a single
unit's treatment effect $Y_i(1) - Y_i(0)$ can never be computed directly.

## Key equations

**Average treatment effect (ATE).** The canonical experimental estimand:

$$\tau = \mathbb{E}\big[Y(1) - Y(0)\big]. \tag{1.2}$$

where $\tau$ (tau) is the average treatment effect, $Y(1)$ and $Y(0)$ are the
two potential outcomes of a unit, $Y(1) - Y(0)$ is that unit's own treatment
effect (never observable, by (1.1)), and $\mathbb{E}[\cdot]$ averages it over the
whole population $P$.

[Randomisation](../terms/randomisation.md) makes $A \perp\!\!\!\perp \big(Y(1), Y(0)\big)$, which turns the
unobservable $(1.2)$ into an observable [contrast](../terms/contrast.md) of group means:

$$\tau = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0]. \tag{1.3}$$

where $\mathbb{E}[Y \mid A=1]$ is read "the average observed outcome among
units that received treatment", and $A \perp\!\!\!\perp B$ means "$A$ is
independent of $B$": under randomisation, which units get treated carries no
information about their potential outcomes.

This one line is why randomisation matters. Without it, $(1.3)$ estimates an
*association*, and the gap between $(1.2)$ and $(1.3)$ is [confounding](../terms/confounder.md) [bias](../terms/bias.md).

**[Variance](../terms/variance.md) components and the unit of inference.** Suppose unit $i$ (a donor)
has true value $\mu_i$, and we take $m$ technical measurements $Y_{ij}$ of it:

$$Y_{ij} = \mu + b_i + e_{ij}, \qquad
b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2), \tag{1.4}$$

with $b_i$ (biological) and $e_{ij}$ (technical) independent. The mean of all
$nm$ observations, $\bar{Y}_{\cdot\cdot}$, has variance

$$\operatorname{Var}(\bar{Y}_{\cdot\cdot})
= \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}. \tag{1.5}$$

**Read equation (1.5) carefully - it is the most consequential formula in this
entire document.** The biological variance term $\sigma_b^2/n$ is divided by
$n$, the number of *donors*, and is completely unaffected by $m$. As
$m \to \infty$ the second term vanishes but the first does not:

$$\lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}. \tag{1.6}$$

Sequencing one donor a million times, or profiling 50,000 cells from three
mice, buys you precision about *those three mice* and nothing about the
population of mice. [Pseudoreplication](../terms/pseudoreplication.md) is the error of putting $nm$ where
equation (1.5) demands $n$; the standard error is then too small by a factor of
roughly $\sqrt{1 + (m-1)\rho}$, where

$$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2} \tag{1.7}$$

is the **[intraclass correlation](../terms/intraclass-correlation.md) (ICC)**. The quantity

$$\mathrm{DE} = 1 + (m-1)\rho \tag{1.8}$$

is the **[design effect](../terms/design-effect.md)**: the factor by which clustering inflates the true
variance relative to the naive independent-sample formula. With $m = 500$ cells
per donor and a modest $\rho = 0.05$, $\mathrm{DE} \approx 25.95$, so naive
cell-level standard errors are about $\sqrt{25.95} \approx 5.1$ times too
small. That single number explains most false discoveries in early single-cell
differential-expression literature.[^sc1][^sc2]

![Design effect](../figures/topics/t01_design_effect.png)

*Left: how many times too small a naive standard error is, as cells per donor grow, for three ICCs. Right: the true variance of the mean (blue) levels off at $\sigma_b^2/n$ while the naive formula (red) keeps falling: the gap is pseudoreplication.*

**Effective sample size.** Clustering reduces $nm$ observations to

$$n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}. \tag{1.9}$$

With $n = 3$ donors, $m = 500$ cells, $\rho = 0.05$: $n_{\text{eff}} \approx 57.8$
- not 1500. And note it can never usefully exceed $n/\rho$.

## Assumptions

| Assumption | Meaning | What breaks it |
|---|---|---|
| SUTVA | One unit's treatment does not affect another's outcome | Shared media, cross-contamination, co-housed animals |
| Exchangeability | Treated and control units comparable before treatment | Non-random allocation, batch-confounded groups |
| Positivity | $0 < \Pr(A=1 \mid \mathbf{Z}) < 1$ | A covariate stratum in which everyone got treatment |
| Consistency | The observed $Y$ equals $Y(a)$ for the received $a$ | Ill-defined or heterogeneous "treatment" |

## Diagnostics

- Draw the data-generating hierarchy as a tree before writing code. Count the
  branch points, not the leaves; $n$ lives at the highest randomised level.
- Tabulate design factors against batch. If `table(condition, batch)` is
  block-diagonal, the effect is **unidentifiable**, and no software can fix it.
- Estimate the ICC from pilot data and compute (1.8) before trusting any
  cell-level or read-level p-value.

## Decision rules

1. Write the estimand as an equation before opening the data.
2. $n$ = the number of units that were independently randomised or independently
   sampled from the population of interest. Cells, reads, wells and technical
   replicates are *measurements of* units, not units.
3. If a factor was used to block or pair, it must appear in the model. Pairing
   that is designed in but analysed out throws away the precision you paid for.
4. Confounded designs are a design failure, not an analysis problem.

## Why this topic matters

Learn to translate a biological question into a population, sampling process, [experimental unit](../terms/unit-of-replication.md), outcome, exposure, estimand, and analysis plan. This module prevents the common mistake of choosing a test based only on the appearance of a dataset.

### What it covers

- Population, sample, observational unit, experimental unit, and unit of inference.
- Biological versus technical replication.
- Independent, paired, blocked, repeated-measures, nested, crossed, and factorial designs.
- Randomization, blinding, allocation, balance, and counterbalancing.
- Confounding, [selection bias](../terms/selection-bias-and-immortal-time.md), measurement error, [batch effects](../terms/batch-effect.md), and pseudoreplication.
- Explanatory, predictive, descriptive, exploratory, and confirmatory analysis.
- Estimands: average treatment effect, conditional association, mean difference, [fold change](../terms/fold-change-and-log-fold-change.md), [odds ratio](../terms/logistic-regression-and-odds-ratio.md), rate ratio, and variance explained.
- Pre-specified versus data-driven hypotheses.
- Negative controls, positive controls, [spike-ins](../terms/spike-in-normalisation.md), reference samples, and technical standards.

### Data to practise on

- A two-group cell-culture experiment with biological and technical replicates.
- A paired before-after intervention study.
- A mouse experiment blocked by litter or cage.
- A multi-centre cohort with centre, processing date, and phenotype metadata.
- Single-cell data with cells nested in donors.

### What you should be able to decide

- Identify the sample size that matters for inference.
- Distinguish a treatment effect from a batch or donor effect.
- Decide whether pairing or blocking must appear in the model.
- State the estimand before looking at p-values.

## Sources

[^sc1]: Crowell HL, et al. (2020). muscat detects subpopulation-specific state transitions from multi-sample multi-condition scRNA-seq data. *Nature Communications* 11:6077.
[^sc2]: Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692.

- Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
- Holland PW (1986). Statistics and causal inference. *Journal of the American Statistical Association* 81(396):945-960. [doi](https://doi.org/10.1080/01621459.1986.10478354)
- Hurlbert SH (1984). Pseudoreplication and the design of ecological field experiments. *Ecological Monographs* 54(2):187-211. [doi](https://doi.org/10.2307/1942661)
- Killip S, Mahfoud Z, Pearce K (2004). What is an intracluster correlation coefficient? Crucial concepts for primary care researchers. *Annals of Family Medicine* 2(3):204-208. [doi](https://doi.org/10.1370/afm.141)
- Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
- Lundberg I, Johnson R, Stewart BM (2021). What is your estimand? Defining the target quantity connects statistical evidence to theory. *American Sociological Review* 86(3):532-565. [doi](https://doi.org/10.1177/00031224211004187)
- Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
- Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)

<!-- BEGIN crossref:nav -->
---

Previous: [0.12 A little more maths: logs, slopes and matrices](basics-12-a-little-more-maths-logs-slopes-and-matrices.md) | Next: [Topic 2: Data structures and measurement scales](topic-2-data-structures-and-measurement-scales.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
