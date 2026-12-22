# Topic 37: Measurement error, attenuation, and regression to the mean

**Notebook:** `37` [Python](../../statsPy/notebooks/core/37_measurement_error_and_regression.ipynb) | [R](../../statsR/notebooks/core/37_measurement_error_and_regression.Rmd), step 43 of 72 in the [reading order](../guide/reading-order.md).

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
asymmetry surprises people and it decides where to spend assay effort.

If $\lambda$ is known from replicate measurements, correct by

$$\hat\beta_X = \hat\beta_W / \hat\lambda, \qquad
\widehat{\operatorname{Var}}(\hat\beta_X) = \widehat{\operatorname{Var}}(\hat\beta_W)/\hat\lambda^2. \tag{37.4}$$

With a second noisy measurement available, regression calibration or SIMEX give
the same correction without assuming $\lambda$ known.

**The multivariable trap.** With several predictors measured with error, the
bias is no longer a simple [shrinkage](../terms/shrinkage-and-empirical-bayes.md): error in one predictor can bias the
coefficients of the *others* in either direction. "It only attenuates" is true
for simple regression and false in general.

**[Regression to the mean](../terms/regression-to-the-mean.md).** Let $(Y_1, Y_2)$ be two measurements with common
mean $\mu$, common SD $\sigma$ and [correlation](../terms/correlation.md) $\rho$. Then

$$\mathbb{E}[Y_2 \mid Y_1 = y_1] = \mu + \rho\,(y_1 - \mu), \tag{37.5}$$

so selecting subjects with extreme $y_1$ guarantees an expected move toward
$\mu$ of

$$\mathbb{E}[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho - 1)(y_1 - \mu), \tag{37.6}$$

with **no treatment and no biology required**. The effect is largest when
$\rho$ is small, which is exactly when the assay is noisy.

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

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 36: Multiple testing beyond Benjamini-Hochberg](topic-36-multiple-testing-beyond-benjamini-hochberg.md) | Next: [Topic 38: Meta-analysis and evidence synthesis](topic-38-meta-analysis-and-evidence-synthesis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
