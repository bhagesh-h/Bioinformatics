# Topic 9: Power, sample size, and design optimisation

**Notebook:** `09` [Python](../../statsPy/notebooks/core/09_power_and_sample_size.ipynb) | [R](../../statsR/notebooks/core/09_power_and_sample_size.Rmd), step 18 of 74 in the [reading order](../guide/reading-order.md).

## The question

Given a design, what effects could it reliably detect? Asked *before* the
experiment, this is [power](../terms/power.md) analysis. Asked afterwards, using the observed effect,
it is "post-hoc power" - a deterministic function of the [p-value](../terms/p-value.md) that adds no
information and should never be reported.

## Key equations

**Two-sample z-approximation.** For a difference $\delta$ with common SD
$\sigma$ and $n$ per group, the power of a [two-sided](../terms/one-sided-and-two-sided-tests.md) level-$\alpha$ test is

$$1 - \beta = \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right)
+ \Phi\!\left( \frac{-\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \tag{9.1}$$

where $\delta$ (delta) is the true difference in means, $\sigma$ the SD within
each group, $n$ the number per group, $\sigma\sqrt{2/n}$ the SE of the difference of
two means (each has [variance](../terms/variance.md) $\sigma^2/n$ by (0.28), and variances of
independent quantities add by (0.15)), $\alpha$ the [significance level](../terms/significance-level.md), $\beta$ the [type II error](../terms/type-ii-error.md) rate (so
$1-\beta$ is the power), $\Phi$ the [standard normal](../terms/standard-normal-and-z-score.md) cdf, and $z_q$ the $q$
[quantile](../terms/quantile.md) of $\mathcal N(0,1)$: $z_{0.975} = 1.96$, $z_{0.8} = 0.8416$. The first
term is the chance of a significant result in the right direction, the second
in the wrong direction; the second is negligible unless power is very low.
Inverting the first term gives the sample size per group:

$$n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \sigma^2}{\delta^2}
 = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}}, \qquad d = \delta/\sigma. \tag{9.2}$$

**Lehr's rule of thumb.** For $\alpha = 0.05$ two-sided and 80% power,
$(1.96 + 0.8416)^2 \approx 7.85$, so

$$n \approx \frac{16}{d^2} \ \text{per group}. \tag{9.3}$$

$d = 1$ needs 16/group; $d = 0.5$ needs 64/group; $d = 0.2$ needs 400/group.
Commit (9.3) to memory - it instantly exposes the implausibility of "we found a
small but significant effect with $n = 4$".

**Exact t-based power** replaces the normal with a *non-central* $t$:

$$1-\beta = \Pr\big(|T| > t_{1-\alpha/2,\,\nu}\big), \qquad
T \sim t_{\nu}(\lambda), \quad \lambda = \frac{\delta}{\sigma}\sqrt{\frac{n}{2}}, \tag{9.4}$$

where $T$ is the t statistic computed from data with true difference
$\delta$, $t_\nu(\lambda)$ the *non-central* [t distribution](../terms/t-distribution.md) with
$\nu = 2n - 2$ [degrees of freedom](../terms/degrees-of-freedom.md) and non-centrality parameter $\lambda$ (how far
the true effect pushes the statistic away from 0), and $t_{1-\alpha/2,\,\nu}$
the ordinary critical value. (9.2) underestimates $n$ by 1-2
per group at small sizes; use (9.4) or `pwr::pwr.t.test` for real planning.

**Paired designs.** Substituting (4.3), the effective SD becomes
$\sigma\sqrt{2(1-r)}$, so the required number of *pairs* is

$$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2}. \tag{9.5}$$

At $r = 0.7$, pairing needs 30% of the subjects of the unpaired design.

**Clustered designs.** Multiply by the [design effect](../terms/design-effect.md) (1.8):

$$n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]. \tag{9.6}$$

where $n_{\text{indep}}$ is the sample size from (9.2), $m$ the number of
observations per cluster (for example cells per donor), and $\rho$ (rho) the
[intraclass correlation](../terms/intraclass-correlation.md) (1.7).

The optimal allocation question for single-cell studies falls straight out of
(1.5): with cost $C = n(c_{\text{donor}} + m\,c_{\text{cell}})$, the variance
$\sigma_b^2/n + \sigma_e^2/(nm)$ is minimised subject to fixed cost at

$$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}. \tag{9.7}$$

Equation (9.7) is the formal answer to "more donors or more cells per donor?"
Because $\sigma_b^2$ (donor variability) is typically large in human studies,
$m^*$ is modest and **more donors nearly always wins**.

**Power for [negative-binomial](../terms/negative-binomial-distribution.md) counts.** For [log fold change](../terms/fold-change-and-log-fold-change.md) $\lambda = \log(\mathrm{FC})$,
mean count $\mu$, [dispersion](../terms/dispersion.md) $\phi$, $n$ per group, the variance of the estimated
log fold change is approximately

$$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right), \tag{9.8}$$

so

$$n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}. \tag{9.9}$$

where $\lambda = \log(\mathrm{FC})$ is the true log fold change, $\mu$ the mean
count, $\phi$ the dispersion, and $z_q$ normal quantiles as in (9.1). The
$1/\mu$ term is counting noise, reduced by deeper sequencing; the $\phi$ term is
biological variation, reduced only by more samples.

![Depth versus replicates](../figures/topics/t09_depth_vs_reps.png)

*Power from (9.8) for a 1.5-fold change: more sequencing depth helps only until $1/\mu$ is small next to $\phi$; after that, each curve is stuck at a ceiling that only more samples raise.*

Equation (9.9) contains the entire depth-versus-replicates argument: increasing
sequencing depth raises $\mu$ and shrinks $1/\mu$, but **cannot touch $\phi$**.
Once $\mu \gg 1/\phi$, extra reads buy nothing and only extra samples help. With
a typical human $\phi \approx 0.16$ (BCV $= 0.4$), the floor is reached around
$\mu \approx 6$ counts - which most expressed genes clear easily.

**Multiplicity burden.** Genome-wide testing requires replacing $\alpha$ with the
effective threshold. For [FWER](../terms/family-wise-error-rate.md) control, $\alpha/G$; substituting into (9.2), the
required $n$ grows like $(z_{1-\alpha/(2G)} + z_{1-\beta})^2$, which is only
*logarithmic* in $G$ - a relief. For $G = 10^6$ ([GWAS](../terms/gwas.md), $\alpha = 5\times10^{-8}$),
$z \approx 5.45$ versus $1.96$, so $n$ must grow by a factor of about
$\big((5.45+0.84)/(1.96+0.84)\big)^2 \approx 5.0$.

**Simulation-based power** is the general tool, and the only honest one for
[mixed models](../terms/mixed-model.md), GLMMs and multi-stage pipelines:

$$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}. \tag{9.10}$$

where $B$ is the number of simulated datasets and
$\mathbb{1}\{\cdot\}$ is 1 when the analysis rejects $H_0$ and 0 otherwise: power
is simply the fraction of simulated experiments that reach significance.

Simulate from the *assumed* generative model, run the *exact* analysis pipeline
you will use (including filtering and multiplicity), and count rejections. Its
[Monte Carlo](../terms/monte-carlo-simulation.md) SE is $\sqrt{\hat\pi(1-\hat\pi)/B}$, so $B = 1000$ gives about
$\pm 1.5\%$ - adequate.

## Decision rules

1. Power analysis is prospective. Report the *minimum detectable effect* for the
   design you actually ran, not post-hoc power.
2. State every input ($\delta$, $\sigma$ or $\phi$, $\rho$, $\alpha$, $G$) and
   show a sensitivity curve, because pilot variance estimates are optimistic and
   [biased](../terms/bias.md) downward.
3. Spend on biological replicates before depth, cells, or technical replicates -
   equations (1.6), (9.7) and (9.9) all say the same thing.
4. For any design with clustering or a non-standard model, simulate (9.10).

## Why this topic matters

Learn power as a property of a proposed design, model, [effect size](../terms/effect-size.md), variance, and decision rule-not as a retrospective explanation for a disappointing p-value.

### What it covers

- Alpha, power, effect size, sample size, and variance.
- Minimum detectable and minimum relevant effects.
- Balanced versus unbalanced allocation.
- Gains from paired and blocked designs.
- Biological replication versus deeper sequencing or more cells.
- Power under [overdispersed](../terms/overdispersion.md) counts.
- Multiple-testing burden and discovery power.
- Clustered and longitudinal designs.
- Simulation-based power for complex models.
- Pilot-data uncertainty and optimistic variance estimates.
- Sensitivity curves across plausible parameters.

### Data to practise on

- Two-group continuous outcomes.
- Bulk RNA-seq with different sample sizes and dispersions.
- Single-cell studies varying donors and cells per donor.
- Longitudinal cohorts varying visits and attrition.

### What you should be able to decide

- Decide whether to add donors, cells, sequencing depth, technical replicates, or time points.
- Identify the parameter assumptions driving a power result.
- Separate precision goals from binary significance goals.

## Sources

- Cohen J (1992). A power primer. *Psychological Bulletin* 112(1):155-159. [doi](https://doi.org/10.1037/0033-2909.112.1.155)
- Hoenig JM, Heisey DM (2001). The abuse of power: the pervasive fallacy of power calculations for data analysis. *The American Statistician* 55(1):19-24. [doi](https://doi.org/10.1198/000313001300339897)
- Lehr R (1992). Sixteen S-squared over D-squared: a relation for crude sample size estimates. *Statistics in Medicine* 11(8):1099-1102. [doi](https://doi.org/10.1002/sim.4780110811)
- Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
- Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
- Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 47: Paired, ordered and many-group tests](topic-47-paired-ordered-and-many-group-tests.md) | Next: [Topic 10: Correlation and dependence](topic-10-correlation-and-dependence.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
