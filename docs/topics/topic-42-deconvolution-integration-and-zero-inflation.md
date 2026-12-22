# Topic 42: Deconvolution, integration, and zero-inflation

**Notebook:** `42` [Python](../../statsPy/notebooks/bioinformatics/42_deconvolution_and_integration.ipynb) | [R](../../statsR/notebooks/bioinformatics/42_deconvolution_and_integration.Rmd), step 66 of 72 in the [reading order](../guide/reading-order.md).

## The question

Bulk tissue is a mixture. Batches differ. Single-cell counts are mostly zeros.
Which of those three is a modelling problem and which is a myth?

## Key equations

**[Deconvolution](../terms/deconvolution.md).** A bulk profile is a weighted sum of cell-type signatures,

$$y = S w + \varepsilon, \qquad w_k \ge 0, \quad \sum_k w_k = 1, \tag{42.1}$$

with $S$ the signature matrix ($G \times K$) and $w$ the proportions. Solve by
constrained [least squares](../terms/least-squares.md),

$$\hat w = \arg\min_{w \ge 0,\ \mathbf{1}^\top w = 1} \| y - Sw \|_2^2, \tag{42.2}$$

optionally with support vector regression or a weighted loss to downweight
high-variance genes.

Three things break it: signatures from the wrong tissue or platform; collinear
signatures for related cell types, which makes $\hat w$ unstable in exactly the
way collinear predictors do in Topic 11; and the fact that the estimates are
**[compositional](../terms/compositional-data.md)** (Topic 26), so one cell type rising forces others to fall.

**[Batch integration](../terms/batch-integration.md).** Mutual nearest neighbours estimates a correction from
cells that are reciprocally nearest across batches,

$$\delta_i = \frac{1}{|\mathcal{M}_i|}\sum_{j \in \mathcal{M}_i} (x_j - x_i), \tag{42.3}$$

where $x_i$ is the expression vector of cell $i$, $\mathcal{M}_i$ the set of its
mutual nearest neighbours in the other batch (cells $j$ such that $j$ is among
$i$'s nearest neighbours *and* $i$ among $j$'s), $|\mathcal{M}_i|$ their number,
and $\delta_i$ (delta) the average shift between cell $i$ and its matches: the
estimated batch shift at that point.

MNN then subtracts a smoothed version of $\delta$. The mutual criterion is what
stops it forcing together populations present in only one batch.

Integration trades mixing against biological preservation. Any correction
strong enough to remove all batch signal will remove biology that is correlated
with batch, and if the design is confounded there is no correction that
distinguishes them (Topic 19). Report both a mixing metric and a
biology-preservation metric, never one alone.

**[Zero-inflation](../terms/zero-inflation.md).** A zero-inflated [negative binomial](../terms/negative-binomial-distribution.md) adds a point mass:

$$\Pr(Y = 0) = \pi + (1-\pi)\,\text{NB}(0; \mu, \phi), \qquad
\Pr(Y = y > 0) = (1-\pi)\,\text{NB}(y; \mu, \phi). \tag{42.4}$$

where $\pi$ is the probability of a structural zero (13.10) and
$\text{NB}(y;\mu,\phi)$ the negative binomial probability (0.21) of count $y$
with mean $\mu$ and [dispersion](../terms/dispersion.md) $\phi$.

The question is whether $\pi > 0$ is needed. For **UMI-based** protocols the
answer is generally no: the negative binomial already predicts the observed
number of zeros once the mean-variance relationship is fitted, because a small
$\mu$ produces many zeros by itself. Fitting an unnecessary $\pi$ costs [power](../terms/power.md)
and can distort $\mu$.

The diagnostic is direct: compare observed zeros per gene against the NB
prediction

$$\Pr(Y = 0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}. \tag{42.5}$$

This is (0.21) at $k = 0$ with $r = 1/\phi$: a gene with $\mu = 0.1$ and
$\phi = 0.5$ is zero in about 91% of cells with no inflation at all.

![Zeros in UMI data](../figures/topics/t42_zero_fraction.png)

*Fraction of zero counts per gene against its mean: the points follow the NB prediction (42.5) without any zero inflation; [Poisson](../terms/poisson-distribution.md) (blue) under-predicts zeros only slightly.*

Excess zeros beyond this curve are evidence for inflation; agreement is
evidence against it. Read-based and plate-based protocols behave differently
from [UMI](../terms/umi.md) protocols, so the answer is assay-specific, not universal.

**Cell-cell communication** scores a ligand-receptor pair by combining its
expression in a sender and a receiver cell type,

$$C_{LR}^{(a \to b)} = f\big(\bar{x}_L^{(a)},\ \bar{x}_R^{(b)}\big), \tag{42.6}$$

where $L$ and $R$ are a ligand gene and its receptor gene, $a$ the sender
cell type, $b$ the receiver cell type, $\bar x_L^{(a)}$ the mean expression of
the ligand in type $a$, $\bar x_R^{(b)}$ that of the receptor in type $b$, $f$ a
combining function (commonly the product or geometric mean), and
$C_{LR}^{(a \to b)}$ the communication score.

Each pair is tested by permuting cell-type labels. That null permutes labels but keeps
the same cells, so it tests "is this pair unusual for these cell types", not "do
these cells talk". Scores are also driven by expression magnitude, so abundant
ligands dominate. False-positive rates in benchmarks are high.

## Decision rules

1. Deconvolution signatures must match the tissue and platform, and the output
   is compositional.
2. Report mixing **and** biology preservation after integration.
3. Test for zero-inflation before modelling it. For UMI data, expect not to
   need it.
4. Treat communication scores as a ranked hypothesis list, not inference.

## Why this topic matters

**The decision it supports:** Estimate cell mix and integrate batches with checks.

**What goes wrong without it:** Biology removed with the batch.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 41: Trajectory inference and pseudotime](topic-41-trajectory-inference-and-pseudotime.md) | Next: [Topic 43: Fine-mapping, colocalisation, and heritability](topic-43-fine-mapping-colocalisation-and-heritability.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
