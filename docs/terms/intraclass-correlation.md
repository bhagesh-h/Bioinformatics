# Intraclass correlation

**In words.** The fraction of the total variance that lies *between* units
rather than within them. It is also the correlation between two measurements
on the same unit.

**Formula.**

$$\mathrm{ICC} = \rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}$$

where $\sigma_b^2$ and $\sigma_e^2$ are the between- and within-unit variances
of the [mixed model](mixed-model.md).

**Example.** $\sigma_b^2 = 1$, $\sigma_e^2 = 3$: ICC $= 0.25$.

**Where it appears.** Topics [1](../topics/topic-1-statistical-thinking-for-biological-experiments.md), [14](../topics/topic-14-mixed-multilevel-and-repeated-measures-models.md) eq. (14.3); modules `01`, `14`.
