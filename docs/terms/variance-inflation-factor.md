# Variance inflation factor

**In words.** How much the variance of a coefficient is inflated because its
predictor is correlated with the other predictors.

**Formula.**

$$\mathrm{VIF}_j = \frac{1}{1 - R_j^2}$$

where $R_j^2$ is the $R^2$ from regressing predictor $j$ on all the other
predictors; the standard error grows by $\sqrt{\mathrm{VIF}_j}$.

**Example.** $R_j^2 = 0.8$ gives $\mathrm{VIF} = 5$: the SE is $\sqrt5 = 2.24$
times larger than with an uncorrelated predictor.

**Where it appears.** Topics [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [19](../topics/topic-19-batch-effects-and-unwanted-variation.md), [29](../topics/topic-29-functional-enrichment-and-pathway-statistics.md) eq. (11.12), (29.5); modules `11`, `19`, `29`.
