# Proportional-odds model

**In words.** A regression for an ordered outcome (grades, stages). One
odds ratio describes the chance of being in a *higher* category, the same
for every cut point.

**Formula.** $\operatorname{logit} P(Y \le j \mid x) = \theta_j - x\beta$ for
$j = 0, \dots, K-2$, where $\theta_j$ are ordered thresholds and $\beta$ the
effect of $x$; $e^\beta$ is the odds ratio for a higher category per unit of
$x$.

**Where it appears.** [Topic 48](../topics/topic-48-choosing-a-model-and-ordered-outcomes.md); module `48`.
