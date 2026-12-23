# Mean squared error

**In words.** The average squared distance between an estimate and the truth.
It combines bias and variability, which is why a slightly biased estimator can
beat an unbiased but noisy one.

**Formula.**

$$\operatorname{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big] = \operatorname{Bias}(\hat\theta)^2 + \operatorname{Var}(\hat\theta)$$

**Where it appears.** [Topic 5](../topics/topic-5-estimation-effect-sizes-and-confidence-intervals.md) eq. (5.1); modules `05`, `33`, `40`.
