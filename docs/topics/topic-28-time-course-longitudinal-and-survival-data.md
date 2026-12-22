# Topic 28: Time-course, longitudinal, and survival data

**Notebook:** `28a` [Python](../../statsPy/notebooks/core/28a_survival_and_longitudinal.ipynb) | [R](../../statsR/notebooks/core/28a_survival_and_longitudinal.Rmd), step 34 of 72; `28b` [Python](../../statsPy/notebooks/bioinformatics/28b_survival_biomarkers.ipynb) | [R](../../statsR/notebooks/bioinformatics/28b_survival_biomarkers.Rmd), step 55 of 72 in the [reading order](../guide/reading-order.md).

## The question

Time enters as a trajectory (repeated measurements) or as an outcome
(time-to-event with [censoring](../terms/censoring.md)). These need different machinery.[^surv1]

## Part A: longitudinal trajectories

**Do not analyse repeated visits as independent.** The model is (14.1) with a
[random intercept](../terms/fixed-and-random-effects.md) and slope:

$$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})t_{ij} + \mathbf{x}_i^\top\boldsymbol\gamma + \varepsilon_{ij}, \tag{28.1}$$

$$\begin{pmatrix} b_{0i}\\ b_{1i}\end{pmatrix} \sim
\mathcal{N}\!\left(\mathbf{0},\ \begin{pmatrix}\tau_0^2 & \tau_{01}\\ \tau_{01} & \tau_1^2\end{pmatrix}\right). \tag{28.2}$$

where $y_{ij}$ is the outcome of subject $i$ at visit $j$, $t_{ij}$ the time
of that visit, $\beta_0$ and $\beta_1$ the population intercept and slope,
$b_{0i}$ and $b_{1i}$ subject $i$'s deviations from them, $\mathbf{x}_i$
baseline [covariates](../terms/covariate.md) with coefficients $\boldsymbol\gamma$ (gamma), $\tau_0^2$
and $\tau_1^2$ (tau) the [variances](../terms/variance.md) of intercepts and slopes across subjects, and
$\tau_{01}$ their [covariance](../terms/covariance.md).

The **treatment x time [interaction](../terms/interaction.md)** is the [estimand](../terms/estimand.md) for "do the groups diverge
over time"; a main effect of treatment in (28.1) only describes the baseline
difference.

**Nonlinear trajectories.** Replace $t$ with a [spline](../terms/spline.md) basis (11.13), and test
the difference between smooth curves with a partial F (11.6) comparing
`y ~ ns(t,df) + group` against `y ~ ns(t,df)*group`. This is the standard
approach for expression time courses.

**Cross-sectional $\ne$ longitudinal.** A cross-sectional age association mixes
between-person differences (cohort effects, survival [bias](../terms/bias.md)) with within-person
change. Separate them explicitly by including both the person-mean and the
within-person deviation:

$$y_{ij} = \beta_B\,\bar{t}_i + \beta_W\,(t_{ij}-\bar{t}_i) + \dots \tag{28.3}$$

where $t_{ij}$ is the time-varying covariate (for example age) of person $i$
at visit $j$, $\bar t_i$ that person's average, $\beta_B$ the between-person
effect (do people with higher average $t$ have higher $y$?) and $\beta_W$ the
within-person effect (does $y$ change when the same person's $t$ changes?) -
usually the biological question.

## Part B: survival

**Fundamental quantities.**

$$S(t) = \Pr(T>t), \qquad
h(t) = \lim_{\Delta\to0}\frac{\Pr(t\le T<t+\Delta \mid T\ge t)}{\Delta}
= -\frac{d}{dt}\log S(t), \tag{28.4}$$

$$S(t) = \exp\!\left(-\int_0^t h(u)\,du\right) = \exp\big(-H(t)\big). \tag{28.5}$$

where $T$ is the time to the event, $S(t)$ the *survival function* (the
chance of still being event-free at $t$), $h(t)$ the *[hazard](../terms/hazard-and-hazard-ratio.md)* (the event rate
among those still at risk at $t$), $\Delta$ (delta) a short time window,
$H(t) = \int_0^t h(u)\,du$ the *cumulative hazard*, and $u$ a dummy time
variable for the integral.

**Censoring.** With right-censoring we observe $(\tilde{T}_i, \delta_i)$ where
$\tilde{T}_i = \min(T_i, C_i)$ and $\delta_i = \mathbb{1}\{T_i \le C_i\}$.
Validity requires **non-informative censoring**: $T \perp C$ given covariates.
Dropping censored subjects, or treating the censoring time as an event, both
bias the estimate badly.

**[Kaplan-Meier](../terms/kaplan-meier-curve.md).** At distinct event times $t_{(1)}<\dots<t_{(k)}$ with $d_i$
events among $n_i$ at risk:

$$\hat{S}(t) = \prod_{t_{(i)}\le t}\left(1 - \frac{d_i}{n_i}\right), \tag{28.6}$$

with **Greenwood's** variance

$$\widehat{\operatorname{Var}}\big(\hat{S}(t)\big) = \hat{S}(t)^2
\sum_{t_{(i)}\le t}\frac{d_i}{n_i(n_i-d_i)}. \tag{28.7}$$

where $\hat S(t)$ is the Kaplan-Meier estimate (28.6) and the sum runs over
event times up to $t$, with $d_i$ events among $n_i$ at risk at each.

Build CIs on the $\log(-\log S)$ scale so they stay inside $[0,1]$. Always
display the number-at-risk table: the right tail of a KM curve is estimated from
very few subjects and looks far more precise than it is.

![Kaplan-Meier curves](../figures/glossary/kaplan_meier.png)

*Each step down is an event; ticks mark patients censored (still event-free when last seen).*

**[Log-rank test](../terms/log-rank-test.md).** Summing over event times, with $E_{1i}$ the expected events in
group 1 under $H_0$ and $V_i$ the [hypergeometric](../terms/hypergeometric-distribution.md) variance:

$$Z = \frac{\sum_i (d_{1i} - E_{1i})}{\sqrt{\sum_i V_i}} \ \dot\sim\ \mathcal{N}(0,1),
\qquad E_{1i} = d_i\frac{n_{1i}}{n_i},\quad
V_i = \frac{d_i(n_i-d_i)n_{1i}n_{2i}}{n_i^2(n_i-1)}. \tag{28.8}$$

where $i$ runs over the distinct event times, $d_i$ is the number of events
at that time, $n_i$ the number at risk, $d_{1i}$, $n_{1i}$ and $n_{2i}$ the
events in group 1 and the numbers at risk in groups 1 and 2, and $Z$ the
log-rank statistic: observed minus expected events in group 1, in SE units.

The log-rank test is most powerful under **proportional hazards** and can have
near-zero [power](../terms/power.md) when curves cross.

**Cox proportional hazards.**

$$h_i(t) = h_0(t)\exp\big(\mathbf{x}_i^\top\boldsymbol\beta\big), \tag{28.9}$$

with $h_0$ left unspecified. $\boldsymbol\beta$ is estimated from the partial
[likelihood](../terms/likelihood-and-maximum-likelihood.md), which conditions on the risk set at each event and so cancels $h_0$:

$$L(\boldsymbol\beta) = \prod_{i:\ \delta_i=1}
\frac{\exp(\mathbf{x}_i^\top\boldsymbol\beta)}{\sum_{j\in R(t_i)}\exp(\mathbf{x}_j^\top\boldsymbol\beta)}. \tag{28.10}$$

where the product runs over subjects with an observed event ($\delta_i = 1$),
$t_i$ is subject $i$'s event time, $R(t_i)$ the *risk set* (everyone still
under observation just before $t_i$), and $\mathbf{x}_i$ subject $i$'s
covariates. Each factor is the chance that, given one event happened at $t_i$,
it happened to subject $i$ rather than anyone else at risk.

$e^{\beta_k}$ is a **hazard ratio**: a ratio of instantaneous event rates among
those still at risk, *not* a risk ratio and not a ratio of survival times.
Effective sample size for a Cox model is the **number of events**, not the
number of subjects: with two equal groups and $d$ events, the [standard error](../terms/standard-error.md) of
the log hazard ratio is about $2/\sqrt{d}$.[^schoenfeld] The usual guidance is $\ge 10$ events per covariate.

**Checking proportional hazards.** Scaled Schoenfeld [residuals](../terms/residual.md) should have zero
slope against (transformed) time:

$$\mathbb{E}\big[s^{*}_{ik}\big] + \hat\beta_k \approx \beta_k(t). \tag{28.11}$$

where $s^{*}_{ik}$ is the scaled Schoenfeld residual of covariate $k$ at the
$i$-th event, $\hat\beta_k$ its Cox coefficient, and $\beta_k(t)$ the coefficient
allowed to change with time. A flat line of $s^* + \hat\beta_k$ against time
means proportional hazards hold.

If PH fails: stratify on the offending covariate, add a time-varying
coefficient $\beta_k(t)$, or switch estimand to restricted mean survival time,

$$\mathrm{RMST}(\tau) = \int_0^{\tau} S(t)\,dt, \tag{28.12}$$

where $\tau$ (tau) is a fixed time horizon chosen in advance and
$\mathrm{RMST}(\tau)$ the area under the survival curve up to $\tau$: the
average event-free time within the first $\tau$ units.

The RMST difference between groups is interpretable in months of life gained and
requires no PH assumption. RMST is increasingly preferred when hazards are
non-proportional.

**[Competing risks](../terms/competing-risks.md).** With a competing event, $1 - \hat{S}_{\mathrm{KM}}$
**overestimates** the probability of the event of interest. Use the cause-specific
cumulative incidence function:

$$\mathrm{CIF}_k(t) = \int_0^t S(u^-)\,h_k(u)\,du. \tag{28.13}$$

where $k$ labels the event type of interest, $h_k$ its cause-specific hazard,
$S(u^-)$ the chance of being free of *every* event type just before time $u$,
and $\mathrm{CIF}_k(t)$ the probability of having had event $k$ by time $t$.

![RMST and competing risks](../figures/topics/t28_rmst_competing.png)

*Left: the shaded area between the survival curves up to $\tau$ is the RMST difference, in years. Right: when death prevents relapse, 1 - KM (red) overstates the risk of relapse; the cumulative incidence (blue) does not.*

Model cause-specific hazards for aetiology; use Fine-Gray subdistribution
hazards for absolute risk prediction.

**Two biases to name explicitly.**

*[Immortal time bias](../terms/selection-bias-and-immortal-time.md)*: classifying subjects by an exposure that can only occur
after time zero (e.g. "responders") guarantees the exposed group survived long
enough to be classified. Fix with time-dependent covariates or landmark
analysis.

*Optimal cut-point bias*: dichotomising a continuous biomarker at the
"most significant" cut-point and reporting the resulting [p-value](../terms/p-value.md) is a
maximally-selected statistic with a badly inflated [Type I error](../terms/type-i-error.md). Keep the
biomarker continuous (with splines if needed), or pre-specify the cut-point and
validate externally.

## Decision rules

1. Repeated measures -> [mixed model](../terms/mixed-model.md) with treatment x time (28.1); report the
   interaction, and separate between- from within-person effects (28.3).
2. Time-to-event -> Kaplan-Meier + Cox, with a PH check (28.11) and an
   at-risk table.
3. Count events, not subjects, when judging power.
4. Competing risks -> CIF (28.13), never $1-\mathrm{KM}$.
5. Never dichotomise a biomarker at a data-chosen optimal cut-point.

## Why this topic matters

Learn to model time as more than a set of unrelated group labels. For expression time courses, regression splines and treatment-by-time interactions can test differences between smooth trajectories; survival analyses require censoring-aware estimands and models.[^42][^43]

### What it covers

- Cross-sectional age effects versus within-subject change.
- Baseline adjustment and change scores.
- Repeated-measures mixed models.
- Random slopes and nonlinear trajectories.
- Splines, generalized additive models, and functional data analysis.
- Treatment-by-time interactions.
- Irregular observation times and informative dropout.
- Time-to-event outcomes, censoring, and risk sets.
- Kaplan-Meier estimation and log-rank tests.
- Cox proportional-hazards models.
- Proportional-hazards diagnostics.
- Competing risks and multi-state models.
- Time-dependent covariates and landmarking.
- Longitudinal-survival joint models.

### Data to practise on

- Repeated omics from ageing cohorts.
- Perturbation time-course RNA-seq.
- Serial immune profiling.
- Clinical survival data linked to molecular biomarkers.

### What you should be able to decide

- Decide whether the target is cross-sectional difference, individual change, trajectory difference, or event risk.
- Avoid treating repeated visits as independent.
- Use flexible time functions when linearity is implausible.
- Check whether a biomarker is prognostic, predictive, time-varying, or affected by immortal-time bias.

## Real data to try

**TCGA** via `curatedTCGAData` or `TCGAbiolinks`; `survival::lung` (ships with
R, no download) for mechanics.

```r
library(survival)
fit <- survfit(Surv(time, status) ~ sex, data = lung)
```

On TCGA, try the module's optimal-cut-point experiment on genes you have no
prior reason to believe in. The rate at which "significant" cut-points appear
is the point.

## Sources

[^surv1]: Therneau TM, Grambsch PM (2000). *Modeling Survival Data: Extending the Cox Model.* Springer.
[^42]: [[PDF] limma: Linear Models for Microarray and RNA-Seq Data User's Guide](https://bioconductor.statistik.tu-dortmund.de/packages/3.12/bioc/vignettes/limma/inst/doc/usersguide.pdf)
[^43]: [moanin: An R Package for Time Course RNASeq Data Analysis](https://bioconductor.uib.no/packages/3.19/bioc/manuals/moanin/man/moanin.pdf)
[^schoenfeld]: Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. *Biometrics* 39(2):499-503. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6354290/)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 19: Batch effects and unwanted variation](topic-19-batch-effects-and-unwanted-variation.md) | Next: [Topic 31: Statistical learning and biomarker prediction](topic-31-statistical-learning-and-biomarker-prediction.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
