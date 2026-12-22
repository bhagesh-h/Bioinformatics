# Generalised linear model

**In words.** A linear model for outcomes that are not normal: counts,
proportions, yes/no. A *link function* connects the mean to a straight-line
combination of predictors, and a suitable distribution describes the noise.

**Formula.**

$$g\big(\mathbb{E}[Y_i]\big) = \beta_0 + \beta_1 x_{i1} + \dots + \beta_p x_{ip}$$

where $g$ is the [link function](link-function.md) (log for counts, logit for
yes/no) and $Y_i$ follows a Poisson, binomial, negative binomial, or similar
distribution.

**Where it appears.** [Topic 13](../topics/topic-13-generalised-linear-models.md); modules `13`, `20`.
