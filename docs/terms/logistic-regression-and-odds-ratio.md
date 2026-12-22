# Logistic regression and odds ratio

**In words.** A GLM for yes/no outcomes. Its coefficients are log *odds
ratios*: how much the odds of "yes" multiply per unit of the predictor.

**Formula.**

$$\log\frac{\pi_i}{1 - \pi_i} = \beta_0 + \beta_1 x_i,\qquad \mathrm{OR} = e^{\beta_1}$$

where $\pi_i$ is the probability of "yes" for unit $i$ and $\frac{\pi}{1-\pi}$
the *odds*.

**Example.** $\beta_1 = 0.7$ gives $\mathrm{OR} = 2.0$: each unit of $x$
doubles the odds.

**Where it appears.** [Topic 13](../topics/topic-13-generalised-linear-models.md); modules `13`, `31`.
