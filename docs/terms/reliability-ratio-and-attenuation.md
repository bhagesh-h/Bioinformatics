# Reliability ratio and attenuation

**In words.** When a predictor is measured with error, its estimated slope is
pulled towards zero by the share of its observed variance that is real signal.

**Formula.**

$$\lambda = \frac{\sigma_X^2}{\sigma_X^2 + \sigma_U^2},\qquad \mathbb E[\hat\beta_W] = \lambda\,\beta_X$$

where $\sigma_X^2$ is the variance of the true values, $\sigma_U^2$ that of
the measurement error, $\lambda$ the reliability ratio and $\beta_X$ the true
slope.

**Example.** Equal true and error variance give $\lambda = 0.5$: an observed
slope of 0.5 corresponds to a true slope of 1.

**Where it appears.** [Topic 37](../topics/topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) eq. (37.1)-(37.4); module `37`.
