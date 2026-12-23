# Topic 40: Designing a simulation study

**Notebook:** `40` [Python](../../statsPy/notebooks/core/40_simulation_and_benchmarking.ipynb) | [R](../../statsR/notebooks/core/40_simulation_and_benchmarking.Rmd), step 47 of 74 in the [reading order](../guide/reading-order.md).

## The question

Every module in this course evaluates a method by simulation. How do you design
such a study so its conclusions mean something?

## Key equations

**ADEMP.** State the Aims, the Data-generating mechanism, the [Estimand](../terms/estimand.md), the
Methods compared, and the Performance measures, before writing code.[^ademp]

**Performance measures**, for estimates $\hat\theta_1, \dots, \hat\theta_{n_{\text{sim}}}$:

$$\widehat{\text{Bias}} = \bar{\hat\theta} - \theta, \qquad
\widehat{\text{EmpSE}} = \sqrt{\tfrac{1}{n_{\text{sim}}-1}\sum(\hat\theta_j - \bar{\hat\theta})^2}, \tag{40.1}$$

$$\widehat{\text{MSE}} = \tfrac{1}{n_{\text{sim}}}\sum(\hat\theta_j - \theta)^2
 = \widehat{\text{Bias}}^2 + \tfrac{n_{\text{sim}}-1}{n_{\text{sim}}}\widehat{\text{EmpSE}}^2. \tag{40.2}$$

where $\theta$ is the true value used to simulate, $\hat\theta_j$ the estimate
from simulated dataset $j$, $n_{\text{sim}}$ the number of simulated datasets,
$\bar{\hat\theta}$ their average, and EmpSE the empirical standard error.

**[Monte Carlo](../terms/monte-carlo-simulation.md) [standard error](../terms/standard-error.md).** A simulation is itself an experiment and its
results carry uncertainty. For a coverage or rejection proportion $\hat{p}$,

$$\text{MCSE}(\hat p) = \sqrt{\frac{\hat p (1-\hat p)}{n_{\text{sim}}}}, \tag{40.3}$$

so the number of repetitions needed for a target precision is

$$n_{\text{sim}} = \frac{\hat p (1 - \hat p)}{\text{MCSE}^2}. \tag{40.4}$$

where $\hat p$ is the proportion being estimated (for example a rejection
rate) and MCSE the Monte Carlo standard error you want to achieve.

![Monte Carlo standard error](../figures/topics/t40_mcse.png)

*Left: the MCSE of an estimated rate falls only as $1/\sqrt{n_{sim}}$. Right: 100 simulation runs cannot distinguish a 5% error rate from 4% or 6%; 2,000 can.*

Checking whether a test holds its 5% level to within 0.5% needs
$n_{\text{sim}} \approx 1900$. Reporting "the false positive rate was 4%" from
100 runs reports noise.

For [bias](../terms/bias.md), $\text{MCSE}(\widehat{\text{Bias}}) = \widehat{\text{EmpSE}}/\sqrt{n_{\text{sim}}}$.

**Common random numbers.** Comparing methods on the *same* simulated datasets
removes between-dataset variation from the comparison. By (0.15),

$$\operatorname{Var}\big(\hat\theta_A - \hat\theta_B\big) = \operatorname{Var}(\hat\theta_A) + \operatorname{Var}(\hat\theta_B) - 2\operatorname{Cov}(\hat\theta_A, \hat\theta_B) \tag{40.4a}$$

where $\hat\theta_A$ and $\hat\theta_B$ are the performance estimates of methods
$A$ and $B$. On shared datasets the two are positively correlated, the
[covariance](../terms/covariance.md) term is large, and the MCSE of the difference shrinks sharply.
Always compare paired.

**The new method always wins.** Most articles that present a new method say that it is
better than the existing ones. Part of this is optimistic bias: the choice of datasets and
competitors, more care for the own method, and reporting the best of several
variants.[^buchka] A neutral comparison is about the comparison itself, is made by reasonably
neutral authors, and chooses methods, datasets and measures in a rational way.[^boulesteix]
There is a full guide for benchmarks in computational biology.[^weber]

## Decision rules

1. Write ADEMP down before coding. A simulation without a stated estimand
   cannot be wrong, which means it cannot be right.
2. Report MCSE alongside every simulated performance number.
3. Compare methods on shared datasets, not independent ones.
4. Include a case where the method should fail. A benchmark every method passes
   discriminates nothing.
5. Vary one thing at a time, and include the null.
6. If you made one of the methods, fix its variant first and make the final comparison on
   new datasets.

## Why this topic matters

**The decision it supports:** Plan simulations with stated aims and Monte Carlo error.

**What goes wrong without it:** Benchmarks that cannot be wrong.

## Sources
[^ademp]: Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)
[^buchka]: Buchka S, Hapfelmeier A, Gardner PP, Wilson R, Boulesteix AL (2021). On the optimistic performance evaluation of newly introduced bioinformatic methods. *Genome Biology* 22:152. [doi](https://doi.org/10.1186/s13059-021-02365-4)
[^boulesteix]: Boulesteix AL, Lauer S, Eugster MJ (2013). A plea for neutral comparison studies in computational sciences. *PLoS One* 8(4):e61562. [doi](https://doi.org/10.1371/journal.pone.0061562)
[^weber]: Weber LM, et al. (2019). Essential guidelines for computational method benchmarking. *Genome Biology* 20:125. [doi](https://doi.org/10.1186/s13059-019-1738-8)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 39: Conformal prediction and distribution-free uncertainty](topic-39-conformal-prediction-and-distribution-free-uncertainty.md) | Next: [Topic 20: Bulk RNA-seq differential expression](topic-20-bulk-rna-seq-differential-expression.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
