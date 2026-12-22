# Shrinkage and empirical Bayes

**In words.** Pulling noisy individual estimates towards a common value, by an
amount that depends on how noisy each is. Estimated from the data themselves
("empirical Bayes"), it reduces total error. It is why RNA-seq tools can
estimate a dispersion per gene from three replicates.

**Formula.** A shrunken estimate is a precision-weighted average:

$$\tilde\theta_g = w_g\,\hat\theta_g + (1 - w_g)\,\bar\theta,\qquad w_g = \frac{\tau^2}{\tau^2 + \mathrm{SE}_g^2}$$

where $\hat\theta_g$ is feature $g$'s own estimate, $\bar\theta$ the common
value, $\tau^2$ the true spread of the features, and $\mathrm{SE}_g$ the
[standard error](standard-error.md) of feature $g$'s estimate.

**Picture.** ![Shrinkage](../figures/glossary/shrinkage.png)

**Where it appears.** Topics [20](../topics/topic-20-bulk-rna-seq-differential-expression.md), [33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md); modules `20`, `33`.
