# Topic 6: Hypothesis tests and p-values

**Notebook:** `06` [Python](../../statsPy/notebooks/core/06_hypothesis_tests_and_pvalues.ipynb) | [R](../../statsR/notebooks/core/06_hypothesis_tests_and_pvalues.Rmd), step 14 of 74 in the [reading order](../guide/reading-order.md).

## The question

What exactly is the probability that a [p-value](../terms/p-value.md) reports? Misinterpretation here
propagates into every downstream claim.[^asa1][^asa4]

## Key equations

**Definition.** Given a [test statistic](../terms/test-statistic.md) $T$ with observed value $t_{\text{obs}}$
and a null distribution $F_0$, the (upper-tail) p-value is

$$p = \Pr\big(T \ge t_{\text{obs}} \;\big|\; H_0 \text{ and all model assumptions}\big). \tag{6.1}$$

Three things follow immediately from (6.1) and are constantly forgotten:

- $p$ is conditional on $H_0$ **and the entire model**: distribution, [independence](../terms/independence-of-observations.md),
  the [design matrix](../terms/design-matrix.md), the filtering rule. A small $p$ indicts the *conjunction*,
  not just $H_0$.
- $p$ is *not* $\Pr(H_0 \mid \text{data})$. Reversing the conditioning is the
  prosecutor's fallacy.
- $p$ carries no information about magnitude. With $n$ large, any
  $\theta \ne 0$ gives $p \to 0$.

**Uniformity under the null.** If $T$ is continuous with null CDF $F_0$, then
$p = 1 - F_0(T)$ satisfies

$$p \mid H_0 \ \sim\ \mathrm{Uniform}(0,1). \tag{6.2}$$

![p-value histograms](../figures/topics/t08_pvalue_histograms.png)

*The three shapes to recognise, 10,000 tests each: flat when every null is true, a spike on a flat floor when some effects are real, and a sloping hill when the null distribution itself is wrong.*

Equation (6.2) is the foundation of all multiple-testing machinery in Topic 8,
and it is the most useful diagnostic you own: plot the [histogram](../terms/histogram.md) of all
$G$ p-values. Flat with a spike at 0 = healthy. A hump in the middle = wrong
null or correlated features. A slope toward 1 = conservative/discrete test. A
spike at 1 = a discreteness or filtering artefact.

For discrete statistics (small-count Fisher tests, [permutation](../terms/permutation-test.md) p-values),
$\Pr(p \le \alpha) \le \alpha$ with strict inequality - the test is
*conservative*, and lumping discrete with continuous p-values distorts [FDR](../terms/false-discovery-rate.md)
estimation.

**Error rates.**

$$\alpha = \Pr(\text{reject} \mid H_0), \qquad
\beta = \Pr(\text{fail to reject} \mid H_1), \qquad
\text{power} = 1 - \beta. \tag{6.3}$$

where $\alpha$ is the [type I error](../terms/type-i-error.md) rate (rejecting a true null), $\beta$ the
[type II error](../terms/type-ii-error.md) rate (missing a real effect), $H_0$ and $H_1$ the null and
[alternative hypotheses](../terms/null-and-alternative-hypothesis.md), and power the chance of detecting a real effect.

**False positive risk.** The quantity researchers actually care about - the
probability that a "significant" result is a false alarm - depends on the prior
probability $\pi$ that $H_1$ is true:

$$\mathrm{PPV} = \Pr(H_1 \mid \text{reject})
= \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}. \tag{6.4}$$

Substitute a realistic screening scenario: $\pi = 0.10$, [power](../terms/power.md) $= 0.5$
(typical for underpowered biology), $\alpha = 0.05$. Then
$\mathrm{PPV} = (0.5)(0.1)/[(0.5)(0.1) + (0.05)(0.9)] = 0.05/0.095 = 0.526$.
**Nearly half of "significant" findings in that setting are false**, even with
perfect statistical practice. Equation (6.4) is why power (Topic 9) and
multiplicity (Topic 8) are not bureaucracy.

**Type S and Type M errors.** Under low power, conditioning on significance
selects for exaggerated estimates. Define, for true effect $\theta$:

$$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \;\big|\; |\hat\theta| > c\big), \qquad
\text{Type M} = \mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big] \big/ |\theta|. \tag{6.5}$$

where $\hat\theta$ is the estimate, $\theta$ the true effect, $c$ the value an
estimate must exceed to be significant (for example $1.96 \times \mathrm{SE}$),
Type S ("sign") the chance a significant estimate points the wrong way, and
Type M ("magnitude") the factor by which significant estimates exaggerate the
true effect on average.

![Type S and Type M errors](../figures/topics/t06_type_m.png)

*20,000 repeats of an underpowered experiment (true effect 0.5, SE 1). Only the coloured estimates are significant; they average several times the true effect, and some point the wrong way.*

The Type M ratio (the **winner's curse**) routinely exceeds 2-3 in underpowered
studies: published [effect sizes](../terms/effect-size.md) are systematically too big, which is why
replication "fails" even when the effect is real.

**[One-sided](../terms/one-sided-and-two-sided-tests.md) vs two-sided.** A one-sided test at $\alpha$ has the power of a
two-sided test at $2\alpha$ in the predicted direction and *zero* power against
the opposite direction:

$$p_{\text{one-sided}} = \Pr_{H_0}\big(T \ge t_{\text{obs}}\big), \qquad
p_{\text{two-sided}} = 2\min\Big\{\Pr_{H_0}\big(T \ge t_{\text{obs}}\big),\ \Pr_{H_0}\big(T \le t_{\text{obs}}\big)\Big\} \tag{6.5a}$$

where $T$ is the test statistic as it would vary under $H_0$ and $t_{\text{obs}}$
the value computed from the data. For $t_{\text{obs}} = 1.8$ on a $\mathcal N(0,1)$
null, $p_{\text{one-sided}} = 0.036$ and $p_{\text{two-sided}} = 0.072$. Choose the
side from the design, before seeing data, or do not use it.

**Combining independent p-values.** Fisher's method:

$$X^2 = -2\sum_{k=1}^{K}\log p_k \ \sim\ \chi^2_{2K} \quad\text{under } H_0. \tag{6.6}$$

where $p_1, \dots, p_K$ are p-values from $K$ independent studies and
$\chi^2_{2K}$ the [chi-squared distribution](../terms/chi-square-distribution.md) with $2K$ [degrees of freedom](../terms/degrees-of-freedom.md): a
[uniform](../terms/uniform-distribution.md) $p$ gives $-2\log p \sim \chi^2_2$, and independent chi-squares add.

Stouffer's weighted $z$ method is often preferable because it preserves direction:

$$Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \qquad w_k \propto \sqrt{n_k}. \tag{6.7}$$

where $\Phi^{-1}$ is the [standard normal](../terms/standard-normal-and-z-score.md) [quantile](../terms/quantile.md) function (it turns a
one-sided p-value back into a z-score: $\Phi^{-1}(1 - 0.025) = 1.96$), $w_k$ the
weight of study $k$, $n_k$ its sample size, and $Z$ the combined z-score,
compared with $\mathcal N(0,1)$.

**p as surprise: the S-value.** A p-value is easier to keep in proportion on
a log scale:

$$s = -\log_2 p \tag{6.8}$$

where $s$ is the number of heads in a row from a fair coin that would be as
surprising as the result: $p = 0.05$ gives $s = 4.3$, $p = 0.005$ gives
$s = 7.6$. Each halving of $p$ adds one coin flip, so a "significant" $p = 0.04$
is only about one flip more surprising than a "non-significant" $p = 0.08$.
The $-\log_{10} p$ axis of Manhattan and volcano plots (Topics 8, 24) is the
same idea in base 10.

## Decision rules

1. Report the exact p-value alongside the estimate and interval. Never report
   only stars, and never report "$p = \text{n.s.}$".
2. "$p > 0.05$" means the data are compatible with $H_0$ - and also with many
   non-zero effects. Use (5.15) if you want to claim equivalence.
3. Decide sidedness, stopping rule, [covariates](../terms/covariate.md), filtering and the multiplicity
   family **before** the analysis. Everything decided afterwards is exploratory.
4. Check the p-value histogram (6.2) before adjusting anything.

## Why this topic matters

Learn what a test statistic and p-value do-and do not-say. A p-value measures incompatibility between data and a specified model under the tested hypothesis; it is not the probability that the null hypothesis is true and does not encode effect importance.[^9][^6]

### What it covers

- Null and alternative hypotheses.
- Simple versus composite hypotheses.
- One-sided versus two-sided tests.
- Test statistics and reference distributions.
- Exact, asymptotic, permutation, and [bootstrap](../terms/bootstrap.md) tests.
- Type I error, Type II error, power, and false-positive risk.
- Statistical thresholds as decision rules rather than natural boundaries.
- Exact p-values versus inequalities and significance stars.
- Optional stopping, repeated analyses, and researcher degrees of freedom.
- Selective reporting, p-hacking, and HARKing.
- Sensitivity analyses and multiverse analyses.
- Equivalence and non-inferiority tests.

### Data to practise on

- A controlled two-group assay.
- A permutation-compatible [randomized](../terms/randomisation.md) experiment.
- Gene-wise differential-expression results.
- A biomarker study with a pre-specified meaningful effect threshold.

### What you should be able to decide

- State precisely what probability a p-value represents.
- Avoid interpreting `p > 0.05` as proof of no effect.
- Decide whether the question concerns difference, superiority, equivalence, or non-inferiority.
- Interpret the result in the context of model assumptions and study design.

## Sources

[^asa1]: Wasserstein RL, Lazar NA (2016). The ASA statement on p-values: context, process, and purpose. *The American Statistician* 70(2):129-133.
[^asa4]: Greenland S, et al. (2016). Statistical tests, p-values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350.
[^9]: [Exploring the proper use of p-values and confidence intervals ...](https://pmc.ncbi.nlm.nih.gov/articles/PMC12834938/) - Misinterpretation of null-hypothesis tests (p-values) and confidence intervals has been a longstandi...
[^6]: [The ASA Statement on p-Values: Context, Process, and Purpose](https://www.tandfonline.com/doi/full/10.1080/00031305.2016.1154108) - Published in The American Statistician (Vol. 70, No. 2, 2016)

- Breheny P, Stromberg A, Lambert J (2018). p-value histograms: inference and diagnostics. *High-Throughput* 7(3):23. [doi](https://doi.org/10.3390/ht7030023)
- Button KS, et al. (2013). Power failure: why small sample size undermines the reliability of neuroscience. *Nature Reviews Neuroscience* 14(5):365-376. [doi](https://doi.org/10.1038/nrn3475)
- Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)
- Gelman A, Carlin J (2014). Beyond power calculations: assessing Type S (sign) and Type M (magnitude) errors. *Perspectives on Psychological Science* 9(6):641-651. [doi](https://doi.org/10.1177/1745691614551642)
- Greenland S (2019). Valid P-values behave exactly as they should: some misleading criticisms of P-values and their resolution with S-values. *The American Statistician* 73(sup1):106-114. [doi](https://doi.org/10.1080/00031305.2018.1529625)
- Ioannidis JPA (2005). Why most published research findings are false. *PLoS Medicine* 2(8):e124. [doi](https://doi.org/10.1371/journal.pmed.0020124)
- Murdoch DJ, Tsai YL, Adcock J (2008). P-values are random variables. *The American Statistician* 62(3):242-245. [doi](https://doi.org/10.1198/000313008X332421)
- Whitlock MC (2005). Combining probability from independent tests: the weighted Z-method is superior to Fisher's approach. *Journal of Evolutionary Biology* 18(5):1368-1373. [doi](https://doi.org/10.1111/j.1420-9101.2005.00917.x)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 5: Estimation, effect sizes, and confidence intervals](topic-5-estimation-effect-sizes-and-confidence-intervals.md) | Next: [Topic 7: t-tests, rank tests, and permutation tests](topic-7-t-tests-rank-tests-and-permutation-tests.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
