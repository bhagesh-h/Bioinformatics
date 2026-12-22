# Topic 59: Where clock signal comes from, and clocks measured over time

**Notebook:** `59` [Python](../../statsPy/notebooks/bioinformatics/59_clock_signal_and_change.ipynb) | [R](../../statsR/notebooks/bioinformatics/59_clock_signal_and_change.Rmd), step 56 of 72 in the [reading order](../guide/reading-order.md).

## The question

What does an aging clock pick up, why does it bend at old ages and shift
between tissues, how do you find [CpGs](../terms/cpg.md) whose variability grows with age, and
how do you analyse clocks measured repeatedly or built from single cells?

## Key equations

**Accumulated random change.** Feature $j$ starts at a shared ground state
$g_j$ and takes one random step per year, kept between 0 and 1:

$$x_j(k) = \min\big(1, \max\big(0,\ x_j(k-1) + \varepsilon_{jk}\big)\big), \qquad \varepsilon_{jk} \sim N(0, \sigma^2), \quad x_j(0) = g_j, \tag{59.1}$$

where $k$ is age in years and $\sigma$ the size of a step. The limits turn
spreading into a change of the mean, which a linear clock can use.

**A CpG as a two-state switch.** With gain rate $a$ and loss rate $b$ per
year, the methylated share $m(t)$ at age $t$ is

$$m(t) = \pi + (m_0 - \pi)\,e^{-(a + b)t}, \qquad \pi = \frac{a}{a + b}, \tag{59.2}$$

where $m_0$ is the level at birth and $\pi$ the level it settles at. The
curve saturates, so a linear clock bends outside its training ages, and
tissues with faster rates are predicted older as a group.

**Age relative to the species' lifespan** (universal mammalian clock):

$$\text{RelativeAge} = \frac{\text{Age} + G}{L + G}, \qquad \text{loglogAge} = -\log\big(-\log(\text{RelativeAge})\big), \tag{59.3}$$

where $G$ is the gestation time and $L$ the maximum lifespan, in years.

**[Breusch-Pagan test](../terms/breusch-pagan-test.md)** (Koenker's version) for a [variance](../terms/variance.md) that changes with
age:

$$e_i^2 = \gamma_0 + \gamma_1\,\text{age}_i + u_i, \qquad \text{LM} = n R^2_{e^2} \sim \chi^2_1 \text{ under } H_0\!: \gamma_1 = 0, \tag{59.4}$$

where $e_i$ is person $i$'s [residual](../terms/residual.md) from the regression of methylation on
age, $n$ the number of people, and $R^2_{e^2}$ the $R^2$ of the regression of
$e_i^2$ on age.

**Methylation [entropy](../terms/entropy.md)** of person $i$ over $N$ CpGs:

$$H_i = \frac{1}{N}\sum_{j=1}^N \Big[-\beta_{ij}\log_2\beta_{ij} - (1 - \beta_{ij})\log_2(1 - \beta_{ij})\Big], \tag{59.5}$$

where $\beta_{ij}$ is the methylation level of CpG $j$; $H_i = 0$ when every
CpG is fully on or off and 1 when every CpG is at 0.5.

**Reliability of a personal pace** from visits at times $t_1, \dots, t_K$:

$$R = \frac{\sigma_u^2}{\sigma_u^2 + \sigma_e^2 / \sum_k (t_k - \bar t)^2}, \tag{59.6}$$

where $\sigma_u^2$ is the variance of true paces between people,
$\sigma_e^2$ the clock's noise variance at one visit and $\bar t$ the mean
visit time. The [correlation](../terms/correlation.md) between fitted and true paces is $\sqrt R$.

**[Pseudocells](../terms/pseudocell.md).** The mean of $c$ cells of one donor has variance

$$\operatorname{Var}(\bar y_{\text{pseudocell}}) = \sigma^2_{\text{donor}} + \frac{\sigma^2_{\text{cell}}}{c}, \tag{59.7}$$

where $\sigma^2_{\text{donor}}$ is the variance between donors of the same
age and $\sigma^2_{\text{cell}}$ the variance between cells of one donor.
Averaging removes cell noise but not the donor's own deviation.

## Decision rules

1. Do not read a clock's accuracy as evidence of a programme: random
   change from a shared start is enough (59.1).
2. Check a clock's errors by age band and by tissue; saturation (59.2)
   bends it outside the training range, and faster tissues shift as a whole.
3. Test for changes in variance with age (59.4) as well as in mean.
4. In longitudinal clock studies, use chronological age as the time
   variable, keep age and exposure in the same model, and report the
   reliability of personal paces (59.6) before ranking people by them.
5. Split single-cell clock data by donor (59.7), never by cell or
   pseudocell.

## Why this topic matters

**The decision it supports:** how to interpret clock accuracy, clock
residuals and repeated clock measurements.

**What goes wrong without it:** "accelerated aging" that is saturation or a
tissue effect, exposure effects distorted by the choice of time variable,
personal paces that are mostly noise, and single-cell clocks tested on
donors they were trained on.

## Sources

- Meyer DH, Schumacher B. Aging clocks based on accumulating stochastic
  variation. *Nat Aging* 2024;4:871-85.
- Okada D. Application of a mathematical model to clarify the statistical
  characteristics of a pan-tissue DNA methylation clock. *GeroScience*
  2024;46:2001-15.
- Grosser K, Metzler D. Modeling methylation dynamics with simultaneous
  changes in CpG islands. *BMC Bioinformatics* 2020;21:115.
- Lu AT et al. Universal DNA methylation age across mammalian tissues.
  *Nat Aging* 2023;3:1144-66.
- Hannum G et al. Genome-wide methylation profiles reveal quantitative views
  of human aging rates. *Mol Cell* 2013;49:359-67.
- Jacques M et al. [Meta-analysis](../terms/meta-analysis.md) of DNA methylation aging signatures in 17
  human tissues. *Nat Aging* 2026;6:1501-15.
- Grossbach A et al. Maximizing insights from longitudinal epigenetic age
  data: simulations, applications, and practical guidance. *Clin
  Epigenetics* 2024;16:187.
- Li W et al. Single-cell immune aging clocks reveal inter-individual
  heterogeneity during infection and vaccination. *Nat Aging*
  2025;5:607-21.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 54: Aging clocks and mortality scores](topic-54-aging-clocks-and-mortality-scores.md) | Next: [Topic 57: Reading the output of real tools](topic-57-reading-the-output-of-real-tools.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
