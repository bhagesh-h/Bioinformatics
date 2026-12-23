# Bayes factor

**In words.** How many times more probable the data are under one hypothesis
than under another, each averaged over its own prior.

**Formula.**

$$\mathrm{BF}_{10} = \frac{p(y \mid H_1)}{p(y \mid H_0)},\qquad p(y \mid H) = \int p(y \mid \theta, H)\,p(\theta \mid H)\,d\theta$$

where $p(y \mid H)$ is the marginal likelihood of hypothesis $H$ and
$p(\theta \mid H)$ its prior.

**Example.** $\mathrm{BF}_{10} = 10$ means the data are ten times more probable
under $H_1$. With a very diffuse prior under $H_1$ the same data can give
$\mathrm{BF}_{10} < 1$ (Lindley's paradox).

**Where it appears.** Topics [33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md), [43](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) eq. (33.7), (43.1); modules `33`, `43`.
