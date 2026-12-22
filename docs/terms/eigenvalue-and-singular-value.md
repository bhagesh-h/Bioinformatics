# Eigenvalue and singular value

**In words.** The numbers that say how much variation lies along each
principal direction of a data matrix. Singular values come from the singular
value decomposition (SVD); their squares are proportional to the eigenvalues
of the covariance matrix.

**Formula.** For a centred $n \times p$ matrix $\mathbf X$,

$$\mathbf X = \mathbf U\mathbf D\mathbf V^\top,\qquad \lambda_k = \frac{d_k^2}{n-1}$$

where $\mathbf D$ holds the singular values $d_k$, $\mathbf V$ the principal
directions and $\lambda_k$ the variance along direction $k$ (an eigenvalue of
the sample covariance matrix).

**Example.** Singular values 30, 10, 5 give a first component that explains
$900/(900 + 100 + 25) = 88\%$ of the variance.

**Where it appears.** Topics [16](../topics/topic-16-matrix-algebra-for-high-dimensional-biology.md), [17](../topics/topic-17-principal-component-analysis.md); modules `16`, `17`.
