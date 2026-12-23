# Topic 32: Causal inference for observational bioinformatics

**Notebook:** `32` [Python](../../statsPy/notebooks/core/32_causal_inference.ipynb) | [R](../../statsR/notebooks/core/32_causal_inference.Rmd), step 37 of 74 in the [reading order](../guide/reading-order.md).

## The question

Adjusting for more [covariates](../terms/covariate.md) feels safer. It is not. Which covariates to adjust
for is determined by the assumed causal structure, drawn as a causal diagram,[^greenland]
and some adjustments *create* [bias](../terms/bias.md).[^schisterman]

## Key equations

**[Estimands](../terms/estimand.md).**

$$\mathrm{ATE} = \mathbb{E}[Y(1)-Y(0)], \qquad
\mathrm{ATT} = \mathbb{E}\big[Y(1)-Y(0)\mid A=1\big]. \tag{32.1}$$

where $Y(1)$ and $Y(0)$ are potential outcomes (1.1), $A = 1$ marks the
treated, ATE is the average effect in the whole population and ATT the average
effect among those actually treated.

**Identification.** The ATE is identified from observational data under
conditional exchangeability, positivity and consistency:

$$\mathrm{ATE} = \mathbb{E}_{\mathbf{Z}}\Big[\mathbb{E}[Y\mid A=1,\mathbf{Z}] - \mathbb{E}[Y\mid A=0,\mathbf{Z}]\Big]. \tag{32.2}$$

where $\mathbf{Z}$ is the adjustment set and $\mathbb{E}_{\mathbf{Z}}$ averages
over its distribution in the whole population; *conditional exchangeability*
means no unmeasured confounding given $\mathbf{Z}$, *positivity* that every
$\mathbf{Z}$ stratum has treated and untreated units, and *consistency* that
the observed $Y$ equals $Y(a)$ for the treatment $a$ actually received.

Equation (32.2) is **standardisation** (g-formula). Note it averages the
conditional [contrast](../terms/contrast.md) over the covariate distribution - which is *not* the same as
reading a regression coefficient off a model with an [interaction](../terms/interaction.md), and not the
same as the marginal coefficient for non-collapsible measures (Topic 13).

**DAGs and the backdoor criterion.** A set $\mathbf{Z}$ suffices for adjustment
if it (i) blocks every backdoor path from $A$ to $Y$ and (ii) contains no
descendant of $A$. Such a set turns the causal quantity into observable
averages, the *adjustment formula*:

$$\mathbb{E}\big[Y(a)\big] = \sum_{\mathbf{z}} \mathbb{E}\big[Y \mid A = a,\ \mathbf{Z} = \mathbf{z}\big]\,\Pr(\mathbf{Z} = \mathbf{z}) \tag{32.2a}$$

where $Y(a)$ is the potential outcome under treatment level $a$ (1.1) and the
sum runs over all strata $\mathbf{z}$ of the adjustment set: compare treated
and untreated *within* each stratum, then average the strata by how common they
are in the whole population. The three elementary structures:

| Structure | Path | Adjusting for $M$... |
|---|---|---|
| Chain ([mediator](../terms/mediator.md)) | $A \to M \to Y$ | **blocks** the indirect effect - removes real signal |
| Fork ([confounder](../terms/confounder.md)) | $A \leftarrow C \to Y$ | **removes** confounding - do this |
| [Collider](../terms/collider.md) | $A \to K \leftarrow Y$ | **creates** spurious association - never do this |

**Collider bias is the counterintuitive one.** Selecting samples on a variable caused by both exposure and
outcome (hospital admission, sample availability, cell-quality filters that
depend on both condition and a phenotype, "responders only" cohorts) induces an
association where none exists. Adjusting for a collider does the same thing.
COVID-19 studies of people who were tested or in hospital are a known example.[^griffith]
Another one: among babies with a low birth weight, those of smokers die less often,
although smoking raises infant mortality.[^hernandez]

**Do not read every row.** In a model built to estimate the effect of $A$, the
coefficient of a confounder is not the total effect of that confounder. Reading it
that way is called the *table 2 fallacy*.[^westreich]

![Collider bias](../figures/topics/t32_collider.png)

*X and Y are independent in all samples (grey). Keeping only samples that pass a filter depending on both (red) creates a strong negative [correlation](../terms/correlation.md).*

**[Propensity score](../terms/propensity-score.md).**

$$e(\mathbf{Z}) = \Pr(A=1\mid\mathbf{Z}). \tag{32.3}$$

where $e(\mathbf{Z})$ is the *propensity score*: the probability of receiving
treatment for a unit with covariates $\mathbf{Z}$.

The balancing property: conditioning on $e(\mathbf{Z})$ alone suffices -
$A \perp \mathbf{Z} \mid e(\mathbf{Z})$. Inverse probability of treatment
weighting:

$$w_i = \frac{A_i}{\hat{e}(\mathbf{Z}_i)} + \frac{1-A_i}{1-\hat{e}(\mathbf{Z}_i)},
\qquad
\widehat{\mathrm{ATE}} = \frac{1}{n}\sum_i w_i(2A_i-1)Y_i. \tag{32.4}$$

where $A_i$ is 1 for treated and 0 for control, $\hat e(\mathbf{Z}_i)$ the
estimated propensity score, $n$ the number of units, and $w_i$ the weight (the
notebook divides by the sum of the weights in each group instead of by $n$): a treated unit with
$\hat e = 0.2$ counts 5 times, because it represents the many similar units that
were not treated.

Diagnose with **overlap**: plot the propensity distributions by arm. Propensities
near 0 or 1 produce enormous weights and unstable estimates; that is a positivity
violation, and trimming or restricting to the region of common support is more
honest than extrapolating. Check covariate balance after weighting using
standardised mean differences (target $< 0.1$)[^austin1] - **not** by [p-values](../terms/p-value.md), which
depend on sample size. The overlap plot does not tell whether the propensity model is
right.[^austin2]

**Doubly robust (AIPW).** Combine an outcome model $\hat{m}_a$ and a propensity
model:

$$\hat\tau_{\mathrm{AIPW}} = \frac{1}{n}\sum_i\left[
\hat{m}_1(\mathbf{Z}_i) - \hat{m}_0(\mathbf{Z}_i)
+ \frac{A_i\big(Y_i-\hat{m}_1(\mathbf{Z}_i)\big)}{\hat{e}(\mathbf{Z}_i)}
- \frac{(1-A_i)\big(Y_i-\hat{m}_0(\mathbf{Z}_i)\big)}{1-\hat{e}(\mathbf{Z}_i)}\right]. \tag{32.5}$$

where $\hat m_a(\mathbf{Z})$ is the outcome model's prediction for covariates
$\mathbf{Z}$ under treatment $a$, and $\hat\tau_{\mathrm{AIPW}}$ the estimated
average treatment effect (1.2). The last two terms re-weight the outcome
model's [residuals](../terms/residual.md) to correct its bias.

Right in large samples if **either** model is correct.[^funk] If both are wrong, it is
wrong too.

**Mediation.** Decompose a total effect into direct and indirect parts:

$$\mathrm{TE} = \underbrace{\mathrm{NDE}}_{\text{not through } M} + \underbrace{\mathrm{NIE}}_{\text{through } M}, \tag{32.6}$$

$$\mathrm{NIE} = \mathbb{E}\big[Y\big(1, M(1)\big)\big] - \mathbb{E}\big[Y\big(1, M(0)\big)\big]. \tag{32.7}$$

where $M$ is the mediator, $M(a)$ its value under treatment $a$, and
$Y(a, m)$ the outcome under treatment $a$ with the mediator set to $m$. TE is
the total effect, NDE the natural direct effect (not through $M$), and NIE the
natural indirect effect: the change in $Y$ when only the mediator is moved from
its untreated to its treated value.

The classic Baron-Kenny product-of-coefficients approach is valid only without
exposure-mediator interaction and requires **no unmeasured mediator-outcome
confounding** - a strong assumption that randomising $A$ does not deliver.[^richiardi] This
is the correct framing for "is the methylation effect mediated by cell
composition?" and for high-dimensional mediation in omics.

**Sensitivity analysis: the [E-value](../terms/e-value-sensitivity-analysis.md).** The minimum strength of association (on
the risk-ratio scale) that an unmeasured confounder would need with *both*
exposure and outcome to explain away an observed $\mathrm{RR}$:[^vanderweele]

$$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}\,(\mathrm{RR}-1)}. \tag{32.8}$$

For $\mathrm{RR} = 2$, E-value $= 2 + \sqrt{2} \approx 3.41$. Reporting it turns
"residual confounding is possible" into a quantitative claim a reader can judge.

**Target trial emulation.** Write down the [randomised](../terms/randomisation.md) trial you would run -
eligibility, treatment strategies, assignment, time zero, outcome, follow-up,
estimand - and then emulate each component with the observational data.[^hernan]
Mismatches between "time zero" and "eligibility assessment" are the source of
[immortal time bias](../terms/selection-bias-and-immortal-time.md) (Topic 28).

## Decision rules

1. Draw the DAG first. Adjustment sets come from the graph, not from
   "everything available" or stepwise selection.
2. Never adjust for a mediator when estimating a total effect; never adjust for
   or select on a collider.
3. Check positivity and covariate balance, not just model fit.
4. State the untestable assumptions explicitly and quantify sensitivity (32.8).
5. Batch, selection and technical filtering are causal structures too - draw them
   in the DAG.

## Why this topic matters

Learn why regression adjustment does not automatically produce causal effects. Causal inference requires a defined intervention or exposure, a causal structure, assumptions about exchangeability and selection, and sensitivity to unmeasured bias.

### What it covers

- Association, prediction, and causation.
- Potential outcomes and causal estimands.
- Directed acyclic graphs.
- Confounders, mediators, colliders, and instruments.
- Total, direct, and indirect effects.
- Matching, stratification, weighting, and regression adjustment.
- Propensity scores and overlap.
- Target-trial emulation.
- Time-varying confounding.
- Mediation analysis and high-dimensional mediators.
- Negative controls and sensitivity analyses.
- [Mendelian randomization](../terms/instrumental-variable-and-mendelian-randomisation.md) assumptions.
- Batch and selection mechanisms as causal structures.

### Data to practise on

- Observational cohorts linking exposure, omics, and disease.
- Longitudinal ageing data.
- Genetic-instrument and molecular-trait data.
- Case-control molecular profiles with selection concerns.

### What you should be able to decide

- Draw the assumed causal graph before choosing adjustment variables.
- Do not adjust automatically for every available covariate.
- Separate mediation questions from confounding-control questions.
- State causal assumptions that cannot be verified from the data.

## Sources

[^greenland]: Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
[^schisterman]: Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)
[^griffith]: Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
[^hernandez]: Hernandez-Diaz S, Schisterman EF, Hernan MA (2006). The birth weight "paradox" uncovered? *American Journal of Epidemiology* 164(11):1115-1120. [doi](https://doi.org/10.1093/aje/kwj275)
[^westreich]: Westreich D, Greenland S (2013). The table 2 fallacy: presenting and interpreting confounder and modifier coefficients. *American Journal of Epidemiology* 177(4):292-298. [doi](https://doi.org/10.1093/aje/kws412)
[^austin1]: Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
[^austin2]: Austin PC (2009). Balance diagnostics for comparing the distribution of baseline covariates between treatment groups in propensity-score matched samples. *Statistics in Medicine* 28(25):3083-3107. [doi](https://doi.org/10.1002/sim.3697)
[^funk]: Funk MJ, et al. (2011). Doubly robust estimation of causal effects. *American Journal of Epidemiology* 173(7):761-767. [doi](https://doi.org/10.1093/aje/kwq439)
[^richiardi]: Richiardi L, Bellocco R, Zugna D (2013). Mediation analysis in epidemiology: methods, interpretation and bias. *International Journal of Epidemiology* 42(5):1511-1519. [doi](https://doi.org/10.1093/ije/dyt127)
[^vanderweele]: VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
[^hernan]: Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 52: Trees, forests, embeddings and NMF](topic-52-trees-forests-embeddings-and-nmf.md) | Next: [Topic 33: Bayesian reasoning and hierarchical shrinkage](topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
