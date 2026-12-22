# Coefficient

**In words.** A number in a model that says how much the expected outcome
changes per unit change in a predictor, holding the other predictors fixed.
The *intercept* is the expected outcome when every predictor is zero.

**Formula.** In $\mathbb{E}[Y] = \beta_0 + \beta_1 x$, the slope is

$$\beta_1 = \mathbb{E}[Y \mid x + 1] - \mathbb{E}[Y \mid x]$$

**Example.** $\beta_1 = 0.8$ g per week: each extra week of age adds 0.8 g on
average.

**Where it appears.** [Topic 11](../topics/topic-11-linear-regression-as-the-core-framework.md); module `11`.
