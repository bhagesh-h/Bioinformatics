# Bias

**In words.** The average amount by which an estimator misses the truth,
across all possible samples. An unbiased estimator is right *on average*, even
though any single estimate is off.

**Formula.**

$$\operatorname{Bias}(\hat\theta) = \mathbb{E}[\hat\theta] - \theta$$

where $\mathbb{E}[\hat\theta]$ is the average estimate over repeated samples
and $\theta$ the true value.

**Example.** Dividing by $n$ instead of $n-1$ gives a variance estimate whose
average is $\frac{n-1}{n}\sigma^2$: at $n = 2$ it is half the truth, a bias of
$-\sigma^2/2$.

**Where it appears.** [§0.6](../topics/basics-06-estimates-standard-errors-and-why-averaging-works.md), Topic 5, eq. (5.1); modules `F4`, `05`, `37`, `40`.
