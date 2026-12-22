# Topic 41: Trajectory inference and pseudotime

**Notebook:** `41` [Python](../../statsPy/notebooks/bioinformatics/41_trajectory_and_pseudotime.ipynb) | [R](../../statsR/notebooks/bioinformatics/41_trajectory_and_pseudotime.Rmd), step 63 of 70 in the [reading order](../guide/reading-order.md).

## The question

Cells are captured once and killed. What licenses ordering them along a
continuum and calling that time?

## Key equations

**[Pseudotime](../terms/pseudotime.md) as a projection.** Fit a one-dimensional curve $g(t)$ through the
reduced-dimension cloud and assign each cell the arclength of its projection:

$$t_i = \arg\min_t \| z_i - g(t) \|^2. \tag{41.1}$$

where $z_i$ is cell $i$'s position in the reduced space (for example its top
PC scores), $g(t)$ the fitted curve at position $t$ along it, and $t_i$ the
pseudotime of cell $i$: the spot on the curve closest to the cell.

Pseudotime is an **ordering**, not a duration. Equal pseudotime steps are not
equal real-time steps, and the units are arbitrary.

**Testing along a trajectory.** Model expression as a smooth function of
pseudotime with a generalised additive model,

$$\log \mathbb{E}[Y_{gi}] = \log s_i + \sum_{k=1}^{K} \beta_{gk} b_k(t_i), \tag{41.2}$$

where $Y_{gi}$ is the count of gene $g$ in cell $i$, $t_i$ its pseudotime, $b_k$
the $K$ [spline](../terms/spline.md) basis functions (11.13), $\beta_{gk}$ their coefficients, and $s_i$
the [size factor](../terms/size-factor.md); then test
$H_0: \beta_{g1} = \cdots = \beta_{gK} = 0$.

![Pseudotime](../figures/topics/t41_pseudotime.png)

*Left: cells in PC space are projected onto a fitted curve; the position along it is the pseudotime. Right: one gene's counts against pseudotime with a smooth fit (41.2).*

**The double-dipping problem.** The pseudotime $t_i$ in (41.2) was estimated
from the same expression matrix $Y$. Testing genes for association with a
variable derived from those genes inflates the error rate exactly as testing
genes that defined a cluster does (Topic 18). Under a null of no trajectory at
all, (41.2) still produces "significant" genes, because the curve was fitted to
whatever structure the noise contained.

Defences: fit the trajectory on one set of cells and test on another; or use
only a subset of genes to build the trajectory and test the held-out genes; or
compare against a null trajectory fitted to permuted data.

**Uncertainty in the ordering is rarely propagated.** [Bootstrap](../terms/bootstrap.md) the cells,
refit, and compare orderings; the spread is often large near branch points, and
downstream [p-values](../terms/p-value.md) that ignore it are overconfident.

**RNA velocity** estimates a direction from the unspliced-to-spliced ratio,

$$\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s, \tag{41.3}$$

with the steady-state assumption giving $\gamma$ from the slope of $s$ on $u$.
The model assumes constant kinetic rates across cells and genes, which is
frequently violated, and the resulting arrows can be confidently wrong. Treat
velocity as a hypothesis generator.

## Decision rules

1. Report pseudotime as an ordering. Never convert it to hours without external
   calibration.
2. Never test for trajectory-associated genes using the trajectory those genes
   built, unless you split the data.
3. Fit a trajectory to a null dataset before believing yours.
4. Branch assignments near a bifurcation are the least stable part of the
   output; bootstrap them.

## Why this topic matters

**The decision it supports:** Test along pseudotime without circularity.

**What goes wrong without it:** Genes "found" by the ordering they built.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 30: Networks and multivariate integration](topic-30-networks-and-multivariate-integration.md) | Next: [Topic 42: Deconvolution, integration, and zero-inflation](topic-42-deconvolution-integration-and-zero-inflation.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
