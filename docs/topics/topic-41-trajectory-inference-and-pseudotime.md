# Topic 41: Trajectory inference and pseudotime

**Notebook:** `41` [Python](../../statsPy/notebooks/bioinformatics/41_trajectory_and_pseudotime.ipynb) | [R](../../statsR/notebooks/bioinformatics/41_trajectory_and_pseudotime.Rmd), step 65 of 72 in the [reading order](../guide/reading-order.md).

## The question

Cells are captured once and killed. What licenses ordering them along a
continuum and calling that time?[^trapnell]

## Key equations

**[Pseudotime](../terms/pseudotime.md) as a projection.** Fit a one-dimensional curve $g(t)$ through the
reduced-dimension cloud and assign each cell the arclength of its projection:

$$t_i = \arg\min_t \| z_i - g(t) \|^2. \tag{41.1}$$

where $z_i$ is cell $i$'s position in the reduced space (for example its top
PC scores), $g(t)$ the fitted curve at position $t$ along it, and $t_i$ the
pseudotime of cell $i$: the spot on the curve closest to the cell.

Pseudotime is an **ordering**, not a duration. Equal pseudotime steps are not
equal real-time steps, and the units are arbitrary. The direction must come from outside, for
example from a known early gene. Different processes can give the same snapshot of cells, so
some questions about the dynamics cannot be answered from it.[^weinreb] Slingshot[^slingshot]
fits such curves with branches. In a comparison of 45 methods the best choice depended on the size
of the data and the shape of the path.[^saelens]

**Testing along a trajectory.** Model expression as a smooth function of
pseudotime with a generalised additive model,

$$\log \mathbb{E}[Y_{gi}] = \log s_i + \sum_{k=1}^{K} \beta_{gk} b_k(t_i), \tag{41.2}$$

where $Y_{gi}$ is the count of gene $g$ in cell $i$, $t_i$ its pseudotime, $b_k$
the $K$ [spline](../terms/spline.md) basis functions (11.13; used by tradeSeq[^tradeseq]), $\beta_{gk}$ their coefficients, and $s_i$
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

Defences: split the *counts* into two independent tables, build the order with one and test with
the other (count splitting, for [Poisson](../terms/poisson-distribution.md) counts[^split]); or build the trajectory with some genes
and test only the others. Splitting the *cells* does not work: the new cells get their pseudotime
from their own genes.[^split] In the simulation of Module 41, cells without any trajectory gave
nearly 40% false calls without a split, 15% after splitting cells, and 5% after splitting counts.

**Uncertainty in the ordering is rarely propagated.** [Bootstrap](../terms/bootstrap.md) the cells,
refit, and compare orderings; the spread is often large near branch points, and
downstream [p-values](../terms/p-value.md) that ignore it are overconfident.

**RNA velocity**[^velocity] estimates a direction from the unspliced-to-spliced ratio,

$$\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s, \tag{41.3}$$

with the steady-state assumption giving $\gamma$ from the slope of $s$ on $u$.
The model assumes constant kinetic rates across cells and genes, which is
frequently violated, and the resulting arrows can be confidently wrong.[^bergen20][^bergen21][^gorin] Treat
velocity as a hypothesis generator.

## Decision rules

1. Report pseudotime as an ordering. Never convert it to hours without external
   calibration.
2. Never test for trajectory-associated genes using the trajectory those genes
   built, unless you split the counts or the genes.
3. Fit a trajectory to a null dataset before believing yours.
4. Branch assignments near a bifurcation are the least stable part of the
   output; bootstrap them.

## Why this topic matters

**The decision it supports:** Test along pseudotime without circularity.

**What goes wrong without it:** Genes "found" by the ordering they built.

## Sources

[^trapnell]: Trapnell C, et al. (2014). The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells. *Nature Biotechnology* 32(4):381-386. [doi](https://doi.org/10.1038/nbt.2859)
[^weinreb]: Weinreb C, Wolock S, Tusi BK, Socolovsky M, Klein AM (2018). Fundamental limits on dynamic inference from single-cell snapshots. *PNAS* 115(10):E2467-E2476. [doi](https://doi.org/10.1073/pnas.1714723115)
[^slingshot]: Street K, et al. (2018). Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. *BMC Genomics* 19:477. [doi](https://doi.org/10.1186/s12864-018-4772-0)
[^saelens]: Saelens W, Cannoodt R, Todorov H, Saeys Y (2019). A comparison of single-cell trajectory inference methods. *Nature Biotechnology* 37(5):547-554. [doi](https://doi.org/10.1038/s41587-019-0071-9)
[^tradeseq]: Van den Berge K, et al. (2020). Trajectory-based differential expression analysis for single-cell sequencing data. *Nature Communications* 11:1201. [doi](https://doi.org/10.1038/s41467-020-14766-3)
[^split]: Neufeld A, Gao LL, Popp J, Battle A, Witten D (2023). Inference after latent variable estimation for single-cell RNA sequencing data. *Biostatistics* 25(1):270-287. [doi](https://doi.org/10.1093/biostatistics/kxac047)
[^velocity]: La Manno G, et al. (2018). RNA velocity of single cells. *Nature* 560(7719):494-498. [doi](https://doi.org/10.1038/s41586-018-0414-6)
[^bergen20]: Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ (2020). Generalizing RNA velocity to transient cell states through dynamical modeling. *Nature Biotechnology* 38(12):1408-1414. [doi](https://doi.org/10.1038/s41587-020-0591-3)
[^bergen21]: Bergen V, Soldatov RA, Kharchenko PV, Theis FJ (2021). RNA velocity - current challenges and future perspectives. *Molecular Systems Biology* 17(8):e10282. [doi](https://doi.org/10.15252/msb.202110282)
[^gorin]: Gorin G, Fang M, Chari T, Pachter L (2022). RNA velocity unraveled. *PLoS Computational Biology* 18(9):e1010492. [doi](https://doi.org/10.1371/journal.pcbi.1010492)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 30: Networks and multivariate integration](topic-30-networks-and-multivariate-integration.md) | Next: [Topic 42: Deconvolution, integration, and zero-inflation](topic-42-deconvolution-integration-and-zero-inflation.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
