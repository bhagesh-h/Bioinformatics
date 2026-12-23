# Topic 3: Exploratory data analysis

**Notebook:** `03` [Python](../../statsPy/notebooks/core/03_exploratory_data_analysis.ipynb) | [R](../../statsR/notebooks/core/03_exploratory_data_analysis.Rmd), step 11 of 74 in the [reading order](../guide/reading-order.md).

## The question

Does the data match what the assay was supposed to produce - and is any
structure I see technical rather than biological?

## Key equations

**Order statistics and [quantiles](../terms/quantile.md).** Sort the sample to get
$y_{(1)} \le \dots \le y_{(n)}$. The empirical CDF is

$$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \tag{3.1}$$

and the quantile function is its generalised inverse
$\hat{F}_n^{-1}(q) = \inf\{t : \hat{F}_n(t) \ge q\}$. The Dvoretzky-Kiefer-Wolfowitz
inequality bounds how far $\hat F_n$ can stray from the truth:

$$\Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}. \tag{3.2}$$

where $\hat F_n(t)$ is the empirical cdf (the fraction of the $n$ observations
at or below $t$), $F(t)$ the true cdf, $\sup_t$ "the largest gap over all
values $t$", and $\epsilon$ (epsilon) any tolerance you choose. With $n = 6$ and
$\epsilon = 0.3$ the bound is $2e^{-2 \cdot 6 \cdot 0.09} = 2e^{-1.08} \approx 0.68$:
the ECDF may be off by 0.3 somewhere with probability up to 68%.

Equation (3.2) is why an ECDF plot from $n = 6$ tells you very little about
distributional shape, and why "the data look non-normal" is a weak basis for
switching tests in small samples.

**Robust spread.** The median absolute deviation,

$$\mathrm{MAD} = \operatorname{median}_i\big(|y_i - \operatorname{median}(y)|\big), \tag{3.3}$$

is rescaled by $1.4826$ to be a consistent [estimator](../terms/estimator.md) of $\sigma$ under
normality, because $\Phi^{-1}(0.75) \approx 0.6745$ and $1/0.6745 \approx 1.4826$:

$$\hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}. \tag{3.4}$$

MAD has a breakdown point of 50% (half the data can be arbitrarily corrupted
before it fails) versus 0% for the [standard deviation](../terms/standard-deviation.md). This is why MAD-based
[outlier](../terms/outlier.md) thresholds are the scverse-recommended default for single-cell QC:

$$\text{flag cell } i \ \text{if} \ |y_i - \operatorname{median}(y)| > k \cdot \hat\sigma_{\mathrm{MAD}}, \quad k \in \{3,5\}. \tag{3.5}$$

where $y_i$ is the QC metric of cell $i$ (for example log total counts),
$\operatorname{median}(y)$ its median over all cells, $\hat\sigma_{\mathrm{MAD}}$
the rescaled median absolute deviation (3.3), and $k$ the number of robust SDs a
cell may deviate before it is flagged.

**The mean-variance relationship is the assay's fingerprint.** For each feature
$g$ compute $(\bar{y}_g, s_g^2)$ and plot. Then:

$$s_g^2 \approx \bar{y}_g \ \Rightarrow \text{Poisson}; \qquad
s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \ \Rightarrow \text{negative binomial}; \qquad
s_g^2 \approx \text{const} \ \Rightarrow \text{Gaussian-ready}. \tag{3.6}$$

![Mean-variance fingerprint and robust spread](../figures/topics/t03_mean_variance.png)

*Left: each dot is one simulated gene; real counts follow the [NB](../terms/negative-binomial-distribution.md) curve, far above the [Poisson](../terms/poisson-distribution.md) line. Right: replacing a growing share of 50 values by an outlier: the SD explodes at the first bad value, the MAD holds until almost half the data are bad.*

Fitting a curve to (3.6) and reading off $\phi$ is exactly what `edgeR` and
`DESeq2` do internally, and what `voom` converts into precision weights.

**[Skewness](../terms/skewness.md) and kurtosis.** With $m_k = n^{-1}\sum_i (y_i - \bar y)^k$:

$$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3. \tag{3.7}$$

Under normality $\operatorname{Var}(g_1) \approx 6/n$, so with $n = 10$ the
[standard error](../terms/standard-error.md) of skewness is about $0.77$ - a sample skewness of 1.0 is
entirely unremarkable noise. Do not "test for normality and then choose a test".
With few samples the normality test has little [power](../terms/power.md), and with many it flags
departures that do not matter. The habit also distorts the test you report:
with exponential data and $n = 30$, a [t-test](../terms/t-test.md) run only after a passed normality
test was wrong 11% to 17% of the time instead of 5% (Rochon et al. 2012).

**Kernel density estimate.** A [histogram](../terms/histogram.md) depends on where the bins start; a
kernel density estimate does not. Put a small bell (the kernel $K$, usually
the [standard normal](../terms/standard-normal-and-z-score.md) density) on every data point and add them up:

$$\hat f(t) = \frac{1}{nh}\sum_{i=1}^{n} K\!\left(\frac{t - y_i}{h}\right), \qquad h = 0.9\,\min\!\left(s, \frac{\mathrm{IQR}}{1.34}\right) n^{-1/5} \tag{3.8}$$

where $\hat f(t)$ is the estimated density at $t$, $y_i$ the $n$ data points,
$h$ the bandwidth (the width of each bell), $s$ the sample SD and [IQR](../terms/range-and-interquartile-range.md) the
interquartile range. The second formula is Silverman's rule of thumb. A small
$h$ turns noise into peaks; a large $h$ smooths real peaks away. Violin,
raincloud and ridgeline plots are kernel density estimates drawn in different
ways; always show the points or state $h$.

**Outlier and distribution tests used in QC.** Grubbs' test for the single
most extreme value of a sample assumed normal:

$$G = \frac{\max_i |y_i - \bar y|}{s}, \qquad G_{\text{crit}} = \frac{n - 1}{\sqrt n}\sqrt{\frac{t^2}{n - 2 + t^2}}, \quad t = t_{\alpha/(2n),\, n-2}. \tag{3.9}$$

where $\bar y$ and $s$ are the sample mean and SD and $t_{\alpha/(2n), n-2}$ the
upper $\alpha/(2n)$ quantile of a [t distribution](../terms/t-distribution.md) with $n-2$ degrees of
freedom. On skewed data it flags real values; repeated removal compounds this.

The two-sample Kolmogorov-Smirnov statistic is the largest vertical gap
between two ECDFs (3.1):

$$D = \sup_y \big|\hat F_1(y) - \hat F_2(y)\big|. \tag{3.10}$$

where $\hat F_1$ and $\hat F_2$ are the ECDFs of the two samples; it responds
to any difference in location, spread or shape.

A robust distance of sample $i$ from the centre of a PCA plot, over $K$
components with scores $u_{ik}$:

$$z_i = \sqrt{\sum_{k=1}^{K}\left(\frac{u_{ik} - \operatorname{median}_j u_{jk}}{\operatorname{MAD}_k}\right)^2}. \tag{3.11}$$

where $\operatorname{MAD}_k$ is the scaled median absolute deviation (3.4) of
component $k$. Large $z_i$ marks a sample to inspect, not to drop.

## Diagnostics worth running every time

| Plot | Detects |
|---|---|
| [Library size](../terms/library-size.md) / total intensity per sample | Failed or outlier libraries |
| Features detected vs library size | Depth-driven detection [bias](../terms/bias.md) |
| Mean-variance scatter (log-log) | The correct [likelihood](../terms/likelihood-and-maximum-likelihood.md) family (3.6) |
| Sample-sample [correlation](../terms/correlation.md) heatmap | Swaps, batches, outlier specimens |
| [PCA](../terms/principal-component-analysis.md) coloured by every metadata column | Which technical factor dominates |
| Missingness vs mean abundance | MNAR/left-censoring (Topic 15, 25) |
| Per-batch [boxplots](../terms/box-plot.md) of a QC metric | Acquisition drift |

## Decision rules

1. Explore to diagnose data quality and choose a *likelihood*, not to choose a
   *hypothesis*. Choosing the hypothesis after seeing the outcome is HARKing and
   invalidates the [p-value](../terms/p-value.md) you later report.
2. Never delete an outlier without a documented, outcome-independent reason.
   Prefer robust methods or a reported sensitivity analysis (Topic 34).
3. Any preprocessing step that uses the outcome - filtering by group means,
   outcome-aware [normalisation](../terms/normalisation.md) - must be either abandoned or moved inside the
   resampling loop (Topic 31).

## Why this topic matters

Use graphical and numerical summaries to understand distributions, dependence, missingness, outliers, and technical structure before formal modelling. Exploration should diagnose data quality without quietly redefining the hypothesis after seeing results.

### What it covers

- Means, medians, quantiles, [variance](../terms/variance.md), median absolute deviation, skewness, and robust summaries.
- Histograms, empirical cumulative distributions, density plots, boxplots, violin plots, raincloud plots, and dot plots.
- [Scatterplots](../terms/scatter-plot.md), smoothers, hexbin plots, correlation heatmaps, and sample-distance heatmaps.
- Library-size, feature-detection, missingness, and quality-control distributions.
- Mean-variance relationships and [heteroscedasticity](../terms/heteroscedasticity.md).
- Outlier detection versus outlier deletion.
- Stratification by batch, group, sex, donor, centre, time, and processing variables.
- Graphical checks for pairing and repeated measures.
- Data [leakage](../terms/data-leakage.md) caused by exploring test data or outcome-aware preprocessing.

### Data to practise on

- Clinical [covariates](../terms/covariate.md) plus expression measurements.
- RNA-seq library metrics and count distributions.
- Proteomics intensities with left-censoring and missingness.
- Flow-cytometry marker distributions before and after transformation.

### What you should be able to decide

- Decide whether an unusual sample is erroneous, biologically extreme, or influential but valid.
- Choose transformations based on measurement behaviour rather than visual preference.
- Separate exploratory findings from confirmatory claims.

## Sources

- Allen M, et al. (2019). Raincloud plots: a multi-platform tool for robust data visualization. *Wellcome Open Research* 4:63. [doi](https://doi.org/10.12688/wellcomeopenres.15191.2)
- Grubbs FE (1969). Procedures for detecting outlying observations in samples. *Technometrics* 11(1):1-21. [doi](https://doi.org/10.1080/00401706.1969.10490657)
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
- Lun ATL, McCarthy DJ, Marioni JC (2016). A step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor. *F1000Research* 5:2122. [doi](https://doi.org/10.12688/f1000research.9501.2)
- Massart P (1990). The tight constant in the Dvoretzky-Kiefer-Wolfowitz inequality. *Annals of Probability* 18(3):1269-1283. [doi](https://doi.org/10.1214/aop/1176990746)
- Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26(1):139-140. [doi](https://doi.org/10.1093/bioinformatics/btp616)
- Rochon J, Gondan M, Kieser M (2012). To test or not to test: preliminary assessment of normality when comparing two independent samples. *BMC Medical Research Methodology* 12:81. [doi](https://doi.org/10.1186/1471-2288-12-81)
- Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 2: Data structures and measurement scales](topic-2-data-structures-and-measurement-scales.md) | Next: [Topic 4: Probability models and sampling distributions](topic-4-probability-models-and-sampling-distributions.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
