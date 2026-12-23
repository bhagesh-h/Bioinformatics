# Topic 16: Matrix algebra for high-dimensional biology

**Notebook:** `16` [Python](../../statsPy/notebooks/core/16_matrix_algebra.ipynb) | [R](../../statsR/notebooks/core/16_matrix_algebra.Rmd), step 28 of 74 in the [reading order](../guide/reading-order.md).

## The question

A $20{,}000 \times 12$ expression matrix has more features than samples. What
does that do to the algebra, and which decomposition answers which question?

## Key equations

**Inner product, norm, projection.**

$$\mathbf{a}^\top\mathbf{b} = \sum_k a_k b_k = \|\mathbf{a}\|\|\mathbf{b}\|\cos\theta, \qquad
\|\mathbf{a}\| = \sqrt{\mathbf{a}^\top\mathbf{a}}. \tag{16.1}$$

where $\mathbf{a}, \mathbf{b}$ are vectors with entries $a_k, b_k$,
$\mathbf{a}^\top\mathbf{b}$ their inner (dot) product, $\|\mathbf{a}\|$ the
length of $\mathbf{a}$, and $\theta$ the angle between them. For centred vectors,
$\cos\theta$ is exactly the [correlation](../terms/correlation.md) $r$ of (10.2).

The projection of $\mathbf{y}$ onto the span of $\mathbf{x}$:

$$\mathrm{proj}_{\mathbf{x}}(\mathbf{y}) = \frac{\mathbf{x}^\top\mathbf{y}}{\mathbf{x}^\top\mathbf{x}}\,\mathbf{x}. \tag{16.2}$$

where $\mathrm{proj}_{\mathbf{x}}(\mathbf{y})$ is the point on the line through
$\mathbf{x}$ closest to $\mathbf{y}$; the fraction in front is the [least-squares](../terms/least-squares.md)
slope of $\mathbf{y}$ on $\mathbf{x}$ (no intercept).

Compare the scalar in (16.2) with (11.2): **simple regression is a projection**,
and $\hat\beta_1$ is the coordinate of $\mathbf{y}$ along $\mathbf{x}$. If
$\mathbf{x}$ and $\mathbf{y}$ are centred, the same scalar times
$\|\mathbf{x}\|/\|\mathbf{y}\|$ is the correlation (10.2). The three ideas are
one idea.

**Centering and the Gram matrix.** The centering matrix

$$\mathbf{C} = \mathbf{I}_n - \tfrac{1}{n}\mathbf{1}_n\mathbf{1}_n^\top \tag{16.3}$$

is symmetric and idempotent. With $\mathbf{X}$ an $n\times p$ sample-by-feature
matrix and $\tilde{\mathbf{X}} = \mathbf{C}\mathbf{X}$,

$$\mathbf{S} = \frac{1}{n-1}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}} \quad (p\times p, \text{ covariance}),
\qquad \mathbf{K} = \tilde{\mathbf{X}}\tilde{\mathbf{X}}^\top \quad (n\times n, \text{ Gram}). \tag{16.4}$$

$\mathbf{S}$ and $\mathbf{K}$ share the same non-zero [eigenvalues](../terms/eigenvalue-and-singular-value.md). **When
$p \gg n$, always decompose the smaller $n\times n$ matrix.** For 20,000 genes x
12 samples that is a $12\times12$ eigenproblem rather than a
$20{,}000\times20{,}000$ one.

**Rank and identifiability.**

$$\operatorname{rank}(\mathbf{X}) \le \min(n,p). \tag{16.5}$$

where $\operatorname{rank}(\mathbf{X})$ is the number of linearly independent
columns of $\mathbf{X}$ (columns that cannot be written as combinations of the
others), $n$ its number of rows and $p$ its number of columns.

If $\operatorname{rank}(\mathbf{X}) < p$, then $\mathbf{X}^\top\mathbf{X}$ is
singular, (11.2) has no unique solution, and some coefficients are
**not identifiable**. This is the algebra of a confounded design: if batch is
nested perfectly inside condition, the corresponding columns are linearly
dependent, and no amount of software cleverness recovers the separate effects.

**Singular value decomposition - the most useful factorisation.**

$$\mathbf{X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \qquad
\mathbf{U}^\top\mathbf{U} = \mathbf{V}^\top\mathbf{V} = \mathbf{I},\quad
\mathbf{D} = \operatorname{diag}(d_1 \ge \dots \ge d_r > 0). \tag{16.6}$$

where $\mathbf{X}$ is any $n \times p$ matrix of rank $r$, $\mathbf{U}$
($n \times r$) holds the *left singular vectors* (sample patterns), $\mathbf{V}$
($p \times r$) the *right singular vectors* (feature patterns), $\mathbf{D}$ the
diagonal matrix of *singular values* $d_1 \ge \dots \ge d_r$ (how much of $\mathbf{X}$
each pattern pair carries), $\mathbf{I}$ the identity (columns of unit length and
mutually perpendicular), and $\operatorname{diag}(\cdot)$ a matrix with the listed
values on its diagonal and zeros elsewhere.

Consequences you will use constantly:

$$\mathbf{X}^\top\mathbf{X} = \mathbf{V}\mathbf{D}^2\mathbf{V}^\top, \qquad
\mathbf{X}\mathbf{X}^\top = \mathbf{U}\mathbf{D}^2\mathbf{U}^\top, \tag{16.7}$$

so SVD gives both eigendecompositions at once, and does so without ever forming
$\mathbf{X}^\top\mathbf{X}$ - which is why it is numerically superior.

**Eckart-Young theorem.**[^eckart] The best rank-$k$ approximation in Frobenius (and
spectral) norm is the truncated SVD:

$$\mathbf{X}_k = \sum_{j=1}^{k} d_j \mathbf{u}_j\mathbf{v}_j^\top
= \arg\min_{\operatorname{rank}(\mathbf{B})\le k}\|\mathbf{X}-\mathbf{B}\|_F, \qquad
\|\mathbf{X}-\mathbf{X}_k\|_F^2 = \sum_{j>k} d_j^2. \tag{16.8}$$

where $\mathbf{u}_j$ and $\mathbf{v}_j$ are the $j$-th columns of $\mathbf{U}$
and $\mathbf{V}$, $\mathbf{X}_k$ the sum of the first $k$ rank-one layers
$d_j\mathbf{u}_j\mathbf{v}_j^\top$, $\mathbf{B}$ any competing matrix of rank at
most $k$, and $\|\mathbf{M}\|_F = \sqrt{\sum_{ij} M_{ij}^2}$ the *Frobenius norm*
(root sum of squared entries).

![Projection and SVD](../figures/topics/t16_svd.png)

*Left: the projection is the closest point on the line, and the [residual](../terms/residual.md) meets it at a right angle. Middle: a 60 x 40 matrix made of 3 patterns plus noise has 3 large singular values. Right: the squared error left after keeping $k$ components drops sharply until $k = 3$.*

Alter et al. (2000) used the SVD in this way to describe a whole expression
table by a few patterns.[^alter] Equation (16.8) is the theoretical justification for PCA-based denoising, for
latent-factor models, and for the "keep the top $k$ PCs" step in every
single-cell pipeline.

**Moore-Penrose pseudoinverse** handles rank deficiency gracefully:

$$\mathbf{X}^{+} = \mathbf{V}\mathbf{D}^{-1}\mathbf{U}^\top, \qquad
\hat{\boldsymbol\beta}_{\text{min-norm}} = \mathbf{X}^{+}\mathbf{y}. \tag{16.9}$$

where $\mathbf{X}^{+}$ is the pseudoinverse and $\mathbf{D}^{-1}$ inverts only
the non-zero singular values.

This returns the minimum-norm solution among infinitely many - useful, but never
silently: if you needed (16.9), your design was rank-deficient and you should
know why.

**Condition number** quantifies numerical fragility:

$$\kappa(\mathbf{X}) = \frac{d_1}{d_r}. \tag{16.10}$$

where $d_1$ and $d_r$ are the largest and smallest non-zero singular values
of $\mathbf{X}$ (16.6), and $\kappa$ (kappa) the *condition number*.

A very large $\kappa$ means that some columns are nearly combinations of others.
There is no sharp border. For pairs of columns, Dormann et al. (2013) found in
simulations that a correlation above about 0.7 in size is a useful warning
sign.[^dormann] Also, $\kappa(\mathbf{X}^\top\mathbf{X}) = \kappa(\mathbf{X})^2$,
which is why forming the normal equations loses half your significant digits.

**Quadratic forms.** For $\mathbf{y}\sim\mathcal{N}(\boldsymbol\mu,\sigma^2\mathbf{I})$
and symmetric idempotent $\mathbf{A}$ of rank $r$:

$$\frac{\mathbf{y}^\top\mathbf{A}\mathbf{y}}{\sigma^2} \sim \chi^2_{r}\!\left(\frac{\boldsymbol\mu^\top\mathbf{A}\boldsymbol\mu}{\sigma^2}\right). \tag{16.11}$$

where $\mathbf{A}$ is symmetric ($\mathbf{A}^\top = \mathbf{A}$) and
idempotent ($\mathbf{A}\mathbf{A} = \mathbf{A}$, like the hat matrix
$\mathbf{H}$), $r$ its rank, and $\chi^2_r(\cdot)$ the [chi-squared distribution](../terms/chi-square-distribution.md)
with $r$ [degrees of freedom](../terms/degrees-of-freedom.md) and the non-centrality in brackets (0 when the
null holds).

This is the engine behind every [ANOVA](../terms/anova.md) table: $\mathrm{SS}$ terms are quadratic
forms in projection matrices, their df are the ranks, and Cochran's theorem
gives their independence.

## Decision rules

1. Decide which dimension you are decomposing - samples or features - before
   interpreting any output.
2. Use SVD/QR, not explicit inverses.
3. Check $\operatorname{rank}(\mathbf{X})$ and $\kappa(\mathbf{X})$ before
   fitting $G$ models with the same design.
4. Exploit $\mathbf{S} \leftrightarrow \mathbf{K}$ duality (16.4) when $p \gg n$.

## Why this topic matters

Build the linear-algebra foundation needed for [PCA](../terms/principal-component-analysis.md), regression, distances, batch correction, factor models, and multi-omics integration.

### What it covers

- Vectors, matrices, transposition, inner products, norms, and projections.
- Rank, inverse, generalized inverse, and condition number.
- [Covariance](../terms/covariance.md) and correlation matrices.
- Eigenvalues and eigenvectors.
- Singular value decomposition.
- Orthogonality and basis changes.
- Centering and scaling as matrix operations.
- Sparse matrices and computational implications.
- The high-dimensional setting where features greatly exceed samples.

### Data to practise on

- Gene-by-sample expression matrices.
- Cell-by-gene sparse matrices.
- Patient-by-biomarker matrices.
- [Genotype](../terms/genotype.md) dosage matrices.

### What you should be able to decide

- Recognize rank deficiency and collinearity.
- Understand which dimension is being decomposed.
- Predict how centering and scaling change a multivariate analysis.

## Sources

[^eckart]: Eckart C, Young G (1936). The approximation of one matrix by another of lower rank. *Psychometrika* 1(3):211-218. [doi](https://doi.org/10.1007/BF02288367)
[^dormann]: Dormann CF, et al. (2013). Collinearity: a review of methods to deal with it and a simulation study evaluating their performance. *Ecography* 36(1):27-46. [doi](https://doi.org/10.1111/j.1600-0587.2012.07348.x)
[^alter]: Alter O, Brown PO, Botstein D (2000). Singular value decomposition for genome-wide expression data processing and modeling. *PNAS* 97(18):10101-10106. [doi](https://doi.org/10.1073/pnas.97.18.10101)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 15: Missing data, censoring, and measurement limits](topic-15-missing-data-censoring-and-measurement-limits.md) | Next: [Topic 17: Principal component analysis](topic-17-principal-component-analysis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
