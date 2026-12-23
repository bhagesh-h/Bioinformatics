# Topic 37: Measurement error, attenuation, and regression to the mean

**Notebook:** `37` [Python](../../statsPy/notebooks/core/37_measurement_error_and_regression.ipynb) | [R](../../statsR/notebooks/core/37_measurement_error_and_regression.Rmd), step 43 of 74 in the [reading order](../guide/reading-order.md).

## The question

Your predictor is an assay readout, so it is measured with error. What does
that do to your effect estimate, and why did the patients you selected for
extreme values move back toward average?

## Key equations

**Classical measurement error.** You observe $W$ instead of the true $X$:

$$W = X + U, \qquad \mathbb{E}[U] = 0, \quad U \perp X. \tag{37.1}$$

**[Attenuation](../terms/reliability-ratio-and-attenuation.md).** Regressing $Y$ on $W$ rather than $X$ shrinks the slope by the
reliability ratio

$$\lambda = \frac{\sigma_X^2}{\sigma_X^2 + \sigma_U^2} \in (0, 1], \tag{37.2}$$

$$\mathbb{E}[\hat\beta_W] = \lambda \beta_X. \tag{37.3}$$

where $X$ is the true value, $W$ the measured value, $U$ the measurement error,
$\sigma_X^2$ and $\sigma_U^2$ their [variances](../terms/variance.md), $\lambda$ (lambda) the
*reliability ratio* (the share of the observed variance that is real signal),
$\beta_X$ the slope on the true $X$, and $\hat\beta_W$ the slope estimated
using $W$.

![Attenuation and regression to the mean](../figures/topics/t37_attenuation.png)

*Left: noise in the predictor halves the slope when reliability is 0.5. Right: people selected for extreme first measurements are closer to average the second time, with no treatment at all.*

Noise in a **predictor** biases its coefficient toward zero. Noise in the
**outcome** does not [bias](../terms/bias.md) the slope, it only inflates the [standard error](../terms/standard-error.md). That
asymmetry decides where to spend assay effort. In two large cohorts, using a single
baseline value of blood pressure or cholesterol underestimated the link with disease
by about a third in the first decade and about a half in the second.[^clarke]

If $\lambda$ is known from replicate measurements, correct by

$$\hat\beta_X = \hat\beta_W / \hat\lambda, \qquad
\widehat{\operatorname{Var}}(\hat\beta_X) = \widehat{\operatorname{Var}}(\hat\beta_W)/\hat\lambda^2. \tag{37.4}$$

This variance treats $\hat\lambda$ as known. If you estimate it, the uncertainty is larger.
A second measurement of the same samples gives the estimate:
$\hat\lambda = \widehat{\operatorname{Cov}}(W_1, W_2) / \widehat{\operatorname{Var}}(W_1)$, where $W_1$ and $W_2$
are the two measurements.

**The multivariable trap.** With several predictors measured with error, the
bias is no longer a simple [shrinkage](../terms/shrinkage-and-empirical-bayes.md): error in one predictor can bias the
coefficients of the *others* in either direction. "It only attenuates" is true
for simple regression and false in general. It is one of five common myths about
measurement error.[^vansmeden]

**[Regression to the mean](../terms/regression-to-the-mean.md).** Let $(Y_1, Y_2)$ be two measurements with common
mean $\mu$, common SD $\sigma$ and [correlation](../terms/correlation.md) $\rho$. Then

$$\mathbb{E}[Y_2 \mid Y_1 = y_1] = \mu + \rho\,(y_1 - \mu), \tag{37.5}$$

so selecting subjects with extreme $y_1$ guarantees an expected move toward
$\mu$ of

$$\mathbb{E}[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho - 1)(y_1 - \mu), \tag{37.6}$$

with **no treatment and no biology required**. The effect is largest when
$\rho$ is small, for example when the assay is noisy. It should be considered whenever
a change is seen.[^barnett]

**Baseline values in a trial.** In a [randomised](../terms/randomisation.md) trial, put the first value into the
model (ANCOVA). This is more precise than comparing the changes, and percentage
change is the weakest choice.[^vickers] Without randomisation, the two analyses can
contradict each other, and ANCOVA can be the more biased one.[^vanbreukelen]

## Decision rules

1. Selection on a baseline value $\rightarrow$ expect (37.6) and include a
   control group. A single-arm before-and-after study in a selected group
   measures regression to the mean.
2. Report assay reliability $\lambda$ when a predictor is an assay readout.
3. Do not interpret a small coefficient on a noisy predictor as a small effect.
4. Never adjust for the baseline by selecting on it; adjust for it in the model.

## Why this topic matters

**The decision it supports:** Correct attenuation; never read a pre/post fall as an effect.

**What goes wrong without it:** Diluted effects; illusory improvement.

## Sources

[^clarke]: Clarke R, et al. (1999). Underestimation of risk associations due to regression dilution in long-term follow-up of prospective studies. *American Journal of Epidemiology* 150(4):341-353. [doi](https://doi.org/10.1093/oxfordjournals.aje.a010013)
[^vansmeden]: van Smeden M, Lash TL, Groenwold RHH (2020). Reflection on modern methods: five myths about measurement error in epidemiological research. *International Journal of Epidemiology* 49(1):338-347. [doi](https://doi.org/10.1093/ije/dyz251)
[^barnett]: Barnett AG, van der Pols JC, Dobson AJ (2005). Regression to the mean: what it is and how to deal with it. *International Journal of Epidemiology* 34(1):215-220. [doi](https://doi.org/10.1093/ije/dyh299)
[^vickers]: Vickers AJ (2001). The use of percentage change from baseline as an outcome in a controlled trial is statistically inefficient: a simulation study. *BMC Medical Research Methodology* 1:6. [doi](https://doi.org/10.1186/1471-2288-1-6)
[^vanbreukelen]: Van Breukelen GJ (2006). ANCOVA versus change from baseline: more power in randomized studies, more bias in nonrandomized studies. *Journal of Clinical Epidemiology* 59(9):920-925. [doi](https://doi.org/10.1016/j.jclinepi.2006.02.007)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 36: Multiple testing beyond Benjamini-Hochberg](topic-36-multiple-testing-beyond-benjamini-hochberg.md) | Next: [Topic 38: Meta-analysis and evidence synthesis](topic-38-meta-analysis-and-evidence-synthesis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
