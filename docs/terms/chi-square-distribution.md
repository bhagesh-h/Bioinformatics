# Chi-square distribution

**In words.** The distribution of a sum of squared standard normal values. It
appears whenever you add up squared, standardised discrepancies: goodness of
fit, likelihood-ratio tests, the spread of a sample variance.

**Formula.** If $Z_1, \dots, Z_k$ are independent standard normals,

$$X = \sum_{i=1}^{k} Z_i^{2} \sim \chi^2_k,\qquad \mathbb{E}[X] = k,\quad \operatorname{Var}(X) = 2k$$

where $k$ is the degrees of freedom and $\chi$ is the Greek letter "chi".

**Example.** The sample variance of $n$ normal values satisfies
$(n-1)s^2/\sigma^2 \sim \chi^2_{n-1}$.

**Where it appears.** Topics [4](../topics/topic-4-probability-models-and-sampling-distributions.md), [6](../topics/topic-6-hypothesis-tests-and-p-values.md), [13](../topics/topic-13-generalised-linear-models.md), [38](../topics/topic-38-meta-analysis-and-evidence-synthesis.md); modules `04`, `13`, `38`.
