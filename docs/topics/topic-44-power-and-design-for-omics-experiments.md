# Topic 44: Power and design for omics experiments

**Notebook:** `44` [Python](../../statsPy/notebooks/bioinformatics/44_power_and_design_for_omics.ipynb) | [R](../../statsR/notebooks/bioinformatics/44_power_and_design_for_omics.Rmd), step 69 of 72 in the [reading order](../guide/reading-order.md).

## The question

Given a fixed budget, how many donors, how many cells per donor, and how deep?

## Key equations

**[Variance](../terms/variance.md) of a [pseudobulk](../terms/pseudobulk.md) estimate.** With $n$ donors, $m$ cells per donor and
depth-driven per-cell noise $\sigma_c^2$,

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{nm}, \tag{44.1}$$

![Cells versus donors](../figures/topics/t44_cells_vs_donors.png)

*Variance of a pseudobulk estimate (44.1): each curve flattens at $\sigma_d^2/n$ (dotted) once cells per donor pass about 100; only more donors move the floor down.*

which is eq. (1.5) again. Topic 1 drew the conclusion that cells hit a floor at
$\sigma_d^2/n$, and that is correct. The refinement that matters in practice is
**where** the floor is: in [scRNA-seq](../terms/single-cell-data.md) $\sigma_c^2$ is large, because a single
cell's count for a given gene is a tiny, noisy sample, so the second term
dominates until $m$ is in the hundreds. Cells do buy [power](../terms/power.md), up to a plateau,
and then they buy nothing.

**Three-way design.** Total cost is roughly

$$\text{cost} = n\,(c_d + m\,c_c) \quad\text{with reads per cell } r, \tag{44.2}$$

and detection power depends on $n$, $m$ and $r$ jointly: the probability a cell
type is captured at all,

$$\Pr(\text{cell type observed}) = 1 - (1 - q)^m \tag{44.3}$$

for a type at frequency $q$, and the expression detection probability rising
with $r$ then saturating. Shallow sequencing of many cells usually beats deep
sequencing of few, because (44.3) and the $1/(nm)$ term both improve.[^scpower]

**The [estimand](../terms/estimand.md) decides the design.** Power for differential expression
**between donors** is governed by $n$; power to *find* a rare cell type is
governed by $m$; power to quantify a lowly expressed gene within a cell is
governed by $r$. These are different questions with different optima, and a
design optimal for one can be poor for another.

## Decision rules

1. Name the estimand first, then optimise. "More cells" is not an aim.
2. For between-condition inference, donors dominate. For discovery of rare
   populations, cells dominate.
3. Compute (44.3) before assuming a rare type will appear.
4. Simulate the actual analysis pipeline under the proposed design, rather than
   using a closed-form power formula that does not match it.

## Why this topic matters

**The decision it supports:** Size experiments by donors, depth and [dispersion](../terms/dispersion.md).

**What goes wrong without it:** Underpowered omics studies.

## Sources

[^scpower]: Schmid KT, et al. (2021). scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies. *Nature Communications* 12:6625.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 56: Instruments, mediation and heritability](topic-56-instruments-mediation-and-heritability.md) | Next: [Topic 45: Longitudinal and time-varying causal inference](topic-45-longitudinal-and-time-varying-causal-inference.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
