# Topic 44: Power and design for omics experiments

**Notebook:** `44` [Python](../../statsPy/notebooks/bioinformatics/44_power_and_design_for_omics.ipynb) | [R](../../statsR/notebooks/bioinformatics/44_power_and_design_for_omics.Rmd), step 69 of 72 in the [reading order](../guide/reading-order.md).

## The question

Given a fixed budget, how many donors, how many cells per donor, and how deep? Studies with low
power find little, and what they find is often overestimated.[^button]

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
sequencing of few, because (44.3) and the $1/(nm)$ term both improve.[^scpower] For many purposes
about one read per cell and gene is best,[^zhang] and for genetic studies more people with few
reads per cell beat few people with many reads.[^mandric]

One cell of a type is not enough for an analysis. For at least 10 cells use the [binomial](../terms/binomial-distribution.md)
distribution; SCOPIT calculates it for several types at once.[^scopit]

**How many genes?** With thousands of tests, power becomes the part of the changed genes that is
found. In an experiment with 48 replicates per group, most tools found only 20% to 40% of the
changed genes when they used three replicates. The authors recommend at least six, and twelve for
small changes.[^schurch]

**The noise must come from somewhere.** A [standard deviation](../terms/standard-deviation.md) from a small pilot is very uncertain,
and a study planned with it often has less power than wanted. Plan with an upper confidence limit
of the standard deviation instead.[^browne]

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
5. Do not trust the noise of a small pilot. Use public data or an upper limit.

## Why this topic matters

**The decision it supports:** Size experiments by donors, depth and [dispersion](../terms/dispersion.md).

**What goes wrong without it:** Underpowered omics studies.

## Sources

[^scpower]: Schmid KT, et al. (2021). scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies. *Nature Communications* 12:6625. [doi](https://doi.org/10.1038/s41467-021-26779-7)
[^button]: Button KS, et al. (2013). Power failure: why small sample size undermines the reliability of neuroscience. *Nature Reviews Neuroscience* 14(5):365-376. [doi](https://doi.org/10.1038/nrn3475)
[^zhang]: Zhang MJ, Ntranos V, Tse D (2020). Determining sequencing depth in a single-cell RNA-seq experiment. *Nature Communications* 11:774. [doi](https://doi.org/10.1038/s41467-020-14482-y)
[^mandric]: Mandric I, et al. (2020). Optimized design of single-cell RNA sequencing experiments for cell-type-specific eQTL analysis. *Nature Communications* 11:5504. [doi](https://doi.org/10.1038/s41467-020-19365-w)
[^scopit]: Davis A, Gao R, Navin NE (2019). SCOPIT: sample size calculations for single-cell sequencing experiments. *BMC Bioinformatics* 20:566. [doi](https://doi.org/10.1186/s12859-019-3167-9)
[^schurch]: Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
[^browne]: Browne RH (1995). On the use of a pilot sample for sample size determination. *Statistics in Medicine* 14(17):1933-1940. [doi](https://doi.org/10.1002/sim.4780141709)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 56: Instruments, mediation and heritability](topic-56-instruments-mediation-and-heritability.md) | Next: [Topic 45: Longitudinal and time-varying causal inference](topic-45-longitudinal-and-time-varying-causal-inference.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
