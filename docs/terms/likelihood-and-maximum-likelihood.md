# Likelihood and maximum likelihood

**In words.** The *likelihood* of a parameter value is how probable the
observed data would be if that value were true. *Maximum likelihood* picks the
value that makes the data most probable. Most models in this course are fitted
this way.

**Formula.** For independent observations with pmf or pdf $f(y \mid \theta)$,

$$L(\theta) = \prod_{i=1}^{n} f(y_i \mid \theta),\qquad \ell(\theta) = \log L(\theta) = \sum_{i=1}^{n}\log f(y_i \mid \theta),\qquad \hat\theta_{\text{ML}} = \arg\max_\theta \ell(\theta)$$

where $\prod$ means "multiply together", $\ell$ is the log-likelihood (easier
to work with because logs turn products into sums), and $\arg\max_\theta$
means "the value of $\theta$ at which the expression is largest".

**Example.** Counts 3, 5, 4 from a Poisson: $\ell(\lambda) = -3\lambda + 12\log\lambda + \text{const}$,
maximised at $\hat\lambda = 12/3 = 4$, the sample mean.

**Picture.** ![Likelihood](../figures/glossary/likelihood.png)

**Where it appears.** Topics [4](../topics/topic-4-probability-models-and-sampling-distributions.md), [13](../topics/topic-13-generalised-linear-models.md); modules `04`, `13`.
