# Precision matrix and partial correlation

**In words.** The inverse of the covariance matrix. A zero entry means two
variables are unrelated once all the others are held fixed; the scaled
entries are partial correlations.

**Formula.**

$$\boldsymbol\Theta = \boldsymbol\Sigma^{-1},\qquad \rho_{ij\cdot\text{rest}} = -\frac{\Theta_{ij}}{\sqrt{\Theta_{ii}\Theta_{jj}}}$$

where $\boldsymbol\Sigma$ is the covariance matrix and $\rho_{ij\cdot\text{rest}}$
the partial correlation of variables $i$ and $j$ given all others.

**Example.** $\boldsymbol\Theta = \begin{pmatrix}2 & -1\\-1 & 2\end{pmatrix}$
gives a partial correlation of $1/\sqrt{4} = 0.5$.

**Where it appears.** Topics [10](../topics/topic-10-correlation-and-dependence.md), [30](../topics/topic-30-networks-and-multivariate-integration.md) eq. (10.6), (30.4); modules `10`, `30`.
