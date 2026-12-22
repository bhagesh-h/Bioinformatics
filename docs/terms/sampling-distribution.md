# Sampling distribution

**In words.** The distribution of an estimate across all the samples you
*could* have drawn. You only ever see one estimate, but the spread of this
distribution is what "how much should I trust it?" means.

**Formula.** For the sample mean of $n$ independent values with mean $\mu$
and standard deviation $\sigma$,

$$\bar Y \ \text{has}\ \ \mathbb{E}[\bar Y] = \mu,\quad \operatorname{SD}(\bar Y) = \frac{\sigma}{\sqrt{n}}$$

where $\operatorname{SD}(\bar Y)$ is exactly the
[standard error](standard-error.md).

**Picture.** ![Sampling distribution](../figures/glossary/sampling_distribution.png)

**Where it appears.** [§0.6](../topics/basics-06-estimates-standard-errors-and-why-averaging-works.md), Topic 4; modules `F4`, `04`.
