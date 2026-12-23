# Topic 50: Time, rhythms and hidden states

**Notebook:** `50` [Python](../../statsPy/notebooks/core/50_time_series_and_hidden_states.ipynb) | [R](../../statsR/notebooks/core/50_time_series_and_hidden_states.Rmd), step 26 of 74 in the [reading order](../guide/reading-order.md).

## The question

Measurements taken in order (over time, or along a chromosome) are
correlated with their neighbours. How much does that shrink the
information they carry, how do you detect a daily rhythm, and how do you
recover hidden states such as copy-number segments from noisy ordered data?

## Key equations

**[Autocorrelation](../terms/autocorrelation.md)** at lag $k$ of a series $y_1, \dots, y_n$:

$$r_k = \frac{\sum_{t=1}^{n-k} (y_t - \bar y)(y_{t+k} - \bar y)}{\sum_{t=1}^{n} (y_t - \bar y)^2}. \tag{50.1}$$

where $\bar y$ is the series mean. For an AR(1) process
$y_t = \rho y_{t-1} + \varepsilon_t$, the autocorrelation is $\rho^k$.

**Effective sample size** of the mean of an AR(1) series:

$$n_{\text{eff}} = n\,\frac{1 - \rho}{1 + \rho}, \qquad \operatorname{Var}(\bar y) \approx \frac{\sigma_y^2}{n_{\text{eff}}}. \tag{50.2}$$

where $\sigma_y^2$ is the [variance](../terms/variance.md) of a single reading. Ignoring the
[correlation](../terms/correlation.md) understates the SE by the factor $\sqrt{n/n_{\text{eff}}}$.

**Cosinor model** for a rhythm of period $\tau$:

$$y_t = M + \beta_1 \cos\!\left(\frac{2\pi t}{\tau}\right) + \beta_2 \sin\!\left(\frac{2\pi t}{\tau}\right) + \varepsilon_t, \quad A = \sqrt{\beta_1^2 + \beta_2^2}, \quad \phi = \frac{\tau}{2\pi}\operatorname{atan2}(\beta_2, \beta_1). \tag{50.3}$$

where $M$ is the mesor (mean level), $A$ the amplitude and $\phi$ the time
of the peak. The model is linear in $M, \beta_1, \beta_2$; the F test
against $y_t = M + \varepsilon_t$ tests for a rhythm.

**Stationary distribution** of a Markov chain with transition matrix
$\mathbf P$ ($P_{ij}$ = probability of moving from state $i$ to $j$):

$$\boldsymbol\pi^\top \mathbf P = \boldsymbol\pi^\top, \qquad \sum_i \pi_i = 1. \tag{50.4}$$

where $\pi_i$ is the long-run share of time in state $i$: the eigenvector
of $\mathbf P^\top$ with [eigenvalue](../terms/eigenvalue-and-singular-value.md) 1. A state kept with probability
$P_{ii}$ lasts on average $1/(1 - P_{ii})$ steps.

**Viterbi recursion** for a [hidden Markov model](../terms/hidden-markov-model.md) with emission densities
$f(y \mid j)$:

$$V_t(j) = \log f(y_t \mid j) + \max_i \big[V_{t-1}(i) + \log P_{ij}\big]. \tag{50.5}$$

where $V_t(j)$ is the highest log probability of any state path that ends in
state $j$ at position $t$. Storing the maximising $i$ at each step and
tracing back from $\arg\max_j V_n(j)$ gives the single most likely path.
The parameters ($\mathbf P$, emission means and variances) are estimated by
the [EM algorithm](../terms/mixture-model-and-em.md) (Baum-Welch, Topic 51).

## Decision rules

1. Before computing an SE for ordered data, look at the autocorrelation;
   use $n_{\text{eff}}$ or a model with correlated errors.
2. Test rhythms with a cosinor (or harmonic regression). For genome-wide
   studies, sample every 2 hours over two full cycles (Hughes et al. 2017).
3. Segment ordered noisy data (copy number, chromatin states) with an HMM or
   a changepoint method rather than probe-by-probe calls.

## Why this topic matters

**The decision it supports:** Autocorrelation, cosinor, HMM segmentation.

**What goes wrong without it:** Too-small SEs for ordered data.

## Sources

- Bence JR (1995). Analysis of short time series: correcting for autocorrelation. *Ecology* 76(2):628-639. [doi](https://doi.org/10.2307/1941218)
- Colella S, et al. (2007). QuantiSNP: an objective Bayes hidden-Markov model to detect and accurately map copy number variation using SNP genotyping data. *Nucleic Acids Research* 35(6):2013-2025. [doi](https://doi.org/10.1093/nar/gkm076)
- Cornelissen G (2014). Cosinor-based rhythmometry. *Theoretical Biology and Medical Modelling* 11:16. [doi](https://doi.org/10.1186/1742-4682-11-16)
- Hughes ME, et al. (2017). Guidelines for genome-scale analysis of biological rhythms. *Journal of Biological Rhythms* 32(5):380-393. [doi](https://doi.org/10.1177/0748730417728663)
- Rabiner LR (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE* 77(2):257-286. [doi](https://doi.org/10.1109/5.18626)
- Wang K, et al. (2007). PennCNV: an integrated hidden Markov model designed for high-resolution copy number variation detection in whole-genome SNP genotyping data. *Genome Research* 17(11):1665-1674. [doi](https://doi.org/10.1101/gr.6861907)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 49: Curves, qPCR and derived quantities](topic-49-curves-qpcr-and-derived-quantities.md) | Next: [Topic 15: Missing data, censoring, and measurement limits](topic-15-missing-data-censoring-and-measurement-limits.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
