# Topic 54: Aging clocks and mortality scores

**Notebook:** `54` [Python](../../statsPy/notebooks/bioinformatics/54_aging_clocks.ipynb) | [R](../../statsR/notebooks/bioinformatics/54_aging_clocks.Rmd), step 56 of 74 in the [reading order](../guide/reading-order.md).

## The question

How is an epigenetic aging clock built and validated, how should "age
acceleration" be defined, and how do mortality-trained clocks (PhenoAge,
GrimAge) turn risk into years?

## Key equations

**One-SE rule** for choosing the penalty of a [penalised regression](../terms/lasso-and-ridge-regression.md) by
$K$-fold [cross-validation](../terms/cross-validation.md):

$$\lambda_{1\text{SE}} = \max\big\{\lambda : \overline{\text{CV}}(\lambda) \le \overline{\text{CV}}(\lambda_{\min}) + \text{SE}(\lambda_{\min})\big\}, \qquad \text{SE}(\lambda) = \frac{\operatorname{SD}_k\big(\text{CV}_k(\lambda)\big)}{\sqrt{K}}. \tag{54.1}$$

where $\text{CV}_k(\lambda)$ is the error on fold $k$ and $\lambda_{\min}$
minimises the mean error. It trades a negligible loss of accuracy for a
sparser, more stable model.

**Horvath's age transform.**

$$F(a) = \begin{cases} \log(a + 1) - \log 21, & a \le 20, \\ (a - 20)/21, & a > 20. \end{cases} \tag{54.2}$$

where $a$ is age in years. The clock predicts $F(a)$ and is back-transformed
with $F^{-1}$; the log part reflects faster methylation change in childhood.

**[Age acceleration](../terms/age-acceleration.md).**

$$\text{AA}_{\text{diff}} = \hat a - a, \qquad \text{AMAR} = \hat a / a, \qquad \text{AA}_{\text{res}} = \hat a - (\hat\alpha + \hat\beta a). \tag{54.3}$$

where $\hat a$ is the predicted age and $\hat\alpha + \hat\beta a$ the fitted
regression of $\hat a$ on $a$. Penalised predictions shrink toward the
training mean ($\hat\beta < 1$), so the difference and the ratio are
correlated with age by construction; the [residual](../terms/residual.md) is not.

**Range restriction.** If age is restricted to a band whose SD is a
fraction $u$ of the full SD,

$$r_{\text{restricted}} = \frac{r\,u}{\sqrt{1 - r^2 + r^2 u^2}}. \tag{54.4}$$

where $r$ is the [correlation](../terms/correlation.md) in the full range (bivariate normal
approximation). Compare clocks by error in years, not by $r$ from cohorts of
different spread.

**Gompertz proportional [hazards](../terms/hazard-and-hazard-ratio.md)** and $t$-year risk:

$$h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta} e^{\gamma t}, \qquad P(T \le t \mid \mathbf x) = 1 - \exp\!\Big[-e^{\mathbf x^\top\boldsymbol\beta}\,\frac{e^{\gamma t} - 1}{\gamma}\Big]. \tag{54.5}$$

where $\gamma > 0$ is the rate at which the hazard grows (the Weibull
alternative, $h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta} k t^{k-1}$,
grows as a [power](../terms/power.md) of $t$ instead). The log-likelihood
is $\sum_i [\delta_i(\eta_i + \gamma t_i) - e^{\eta_i}(e^{\gamma t_i} - 1)/\gamma]$
with $\eta_i = \mathbf x_i^\top\boldsymbol\beta$ and $\delta_i$ the event
indicator.

**Phenotypic age.** With $\beta_{\text{age}}$ the age coefficient and
$\bar\eta(a)$ the linear predictor at age $a$ with average biomarkers,

$$\text{PhenoAge} = a + \frac{\eta - \bar\eta(a)}{\beta_{\text{age}}}. \tag{54.6}$$

where $\eta$ is the person's linear predictor. Equal phenotypic age means
equal $t$-year risk.

**Rescaling a score to years** (GrimAge):

$$s_{\text{years}} = \bar a + \frac{\operatorname{SD}(a)}{\operatorname{SD}(s)}\,(s - \bar s). \tag{54.7}$$

where $s$ is the score; a linear change of units only.

**Time-dependent [AUC](../terms/auc.md)** (cumulative cases, dynamic controls):

$$\text{AUC}(t) = P\big(\eta_i > \eta_j \mid T_i \le t,\ \delta_i = 1,\ T_j > t\big). \tag{54.8}$$

where $i$ is a case by time $t$ and $j$ a control still at risk at $t$; with
[censoring](../terms/censoring.md) before $t$, inverse-probability-of-censoring weights are needed.

## Decision rules

1. Train and tune on a training set split by family; report test-set error
   in years, $r$ and the [calibration](../terms/calibration.md) slope. The one-SE rule keeps fewer
   [CpGs](../terms/cpg.md) but can make calibration worse.
2. Define age acceleration as the residual on age.
3. Use penalised Cox for marker selection and a parametric (Gompertz) model
   when risk must be converted to years.
4. Report the gain over age alone, not only the AUC or C-index.
5. With related people, use cluster-robust [standard errors](../terms/standard-error.md) (or a frailty
   model).

## Why this topic matters

**The decision it supports:** One-SE rule, residual acceleration, Gompertz, time-dependent AUC.

**What goes wrong without it:** Acceleration that just re-measures age.

## Sources

- Bell CG, et al. (2019). DNA methylation aging clocks: challenges and recommendations. *Genome Biology* 20:249. [doi](https://doi.org/10.1186/s13059-019-1824-y)
- Dunias ZS, et al. (2024). A comparison of hyperparameter tuning procedures for clinical prediction models: a simulation study. *Statistics in Medicine* 43(6):1119-1134. [doi](https://doi.org/10.1002/sim.9932)
- Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software* 33(1):1-22. [doi](https://doi.org/10.18637/jss.v033.i01)
- Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
- Heagerty PJ, Lumley T, Pepe MS (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics* 56(2):337-344. [doi](https://doi.org/10.1111/j.0006-341X.2000.00337.x)
- Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
- Kirkwood TBL (2015). Deciphering death: a commentary on Gompertz (1825). *Philosophical Transactions of the Royal Society B* 370(1666):20140379. [doi](https://doi.org/10.1098/rstb.2014.0379)
- Levine ME, et al. (2018). An epigenetic biomarker of aging for lifespan and healthspan. *Aging* 10(4):573-591. [doi](https://doi.org/10.18632/aging.101414)
- Lin DY (1994). Cox regression analysis of multivariate failure time data: the marginal approach. *Statistics in Medicine* 13(21):2233-2247. [doi](https://doi.org/10.1002/sim.4780132105)
- Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 53: An epigenome-wide association study, start to finish](topic-53-an-epigenome-wide-association-study-start-to-finish.md) | Next: [Topic 59: Where clock signal comes from, and clocks measured over time](topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
