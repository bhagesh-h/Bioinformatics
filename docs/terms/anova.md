# ANOVA

**In words.** Analysis of variance: splitting the total variation in the
outcome into the part explained by groups and the part left over, and testing
whether the first is larger than chance would give.

**Formula.**

$$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y})^2}_{\text{total}} = \underbrace{\sum_j n_j(\bar{y}_j - \bar{y})^2}_{\text{between groups}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\text{within groups}},\qquad F = \frac{\text{between}/(J-1)}{\text{within}/(n-J)}$$

where $j$ indexes the $J$ groups, $\bar y_j$ is group $j$'s mean, $\bar y$ the
overall mean, and $F$ follows an [F distribution](f-distribution.md) under the
null.

**Where it appears.** [Topic 12](../topics/topic-12-anova-factorial-designs-and-contrasts.md) eq. (12.1); module `12`.
