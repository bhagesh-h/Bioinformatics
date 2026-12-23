# 0.7 Confidence intervals

**Notebook:** `F5` [Python](../../statsPy/notebooks/foundations/F5_confidence_intervals_and_pvalues.ipynb) | [R](../../statsR/notebooks/foundations/F5_confidence_intervals_and_pvalues.Rmd), step 5 of 74 in the [reading order](../guide/reading-order.md).

A single number is a poor answer. "The difference was 2.3 [units](../terms/unit.md)" hides whether
the data could equally well support 0.1 or 5.0.

A **[confidence interval](../terms/confidence-interval.md)** is a range of
values consistent with your data. The standard form, once the central limit
theorem applies:

$$\text{estimate} \ \pm\ c \times \mathrm{SE} \tag{0.34}$$

where $\mathrm{SE}$ is the [standard error](../terms/standard-error.md) of the [estimate](../terms/estimate.md) and $c$ is a
*critical value* chosen so that the interval has the coverage you want. For a
95% interval based on the [normal distribution](../terms/normal-distribution.md), $c = 1.96$, because 95% of a
normal [distribution](../terms/distribution.md) lies within 1.96 [standard deviations](../terms/standard-deviation.md) of its centre (the
glossary's [z-score](../terms/standard-normal-and-z-score.md) entry shows the
picture):

$$\bar{y} \pm 1.96 \times \frac{s}{\sqrt{n}} \tag{0.35}$$

With small [samples](../terms/sample.md) you use the $t$ distribution of eq. (0.24) instead, whose
critical value is slightly larger and widens the interval appropriately:

$$\bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}} \tag{0.36}$$

where $t_{0.975,\,n-1}$ is the value below which 97.5% of a $t_{n-1}$
distribution lies (2.131 for $n = 16$, 2.776 for $n = 5$), leaving 2.5% in each
tail.

**Worked example.** 16 measurements with $\bar{y} = 50.9$ and $s = 11.4$:
$\widehat{\mathrm{SE}} = 11.4/4 = 2.85$, and the 95% interval is
$50.9 \pm 2.131 \times 2.85 = (44.8,\ 57.0)$.

## What "95% confident" actually means

This is worth getting exactly right, because the natural reading is wrong. The
figure below runs the same experiment 50 times and draws the 50 intervals. The
true value is the dashed line:

![50 confidence intervals](../figures/glossary/confidence_interval.png)

> **Correct:** if you repeated the whole experiment many times and computed an
> interval each time, 95% of *those intervals* would contain the true value.

The **procedure** succeeds 95% of the time: in the figure about 47 or 48 of the
50 intervals cross the dashed line. Your particular interval either contains the
truth or does not: there is no [probability](../terms/probability.md) left in it, because the truth is
fixed and your interval is fixed.

> **Incorrect:** "there is a 95% probability the true value lies in my
> interval."

This is a statement about the truth given the data, and as eq. (0.9) showed,
that is the reverse conditional. Getting a statement of that form requires
Bayesian methods and a prior (Topic 33), which give you a *credible* interval.
In practice people read confidence intervals the Bayesian way and are usually
not badly misled, but the distinction becomes real whenever the two disagree.

## How to read one

The **width** is the information content, and it is the part to read first.
By eq. (0.36) it is $2 \times t \times s/\sqrt{n}$: wide when the data are noisy
or $n$ is small.

* Narrow interval: precise estimate, regardless of where it sits.
* Wide interval: your data is consistent with many different answers.
* Interval excludes zero: "significant" at the matching level. But this is the
  *least* interesting thing about it.

Compare these two results, both "non-significant":

![Two non-significant results that mean different things](../figures/stats/ci_two_nonsig.png)

| Result | Reading |
|---|---|
| difference 0.1, CI (-0.2, 0.4) | genuinely no meaningful effect: you have *ruled out* anything large |
| difference 2.5, CI (-0.5, 5.5) | uninformative: a large effect is entirely consistent with this data |

Both have $p > 0.05$. They [mean](../terms/mean.md) completely different things, and only the
interval tells you which you have. **This is the single strongest practical
argument for reporting intervals rather than [p-values](../terms/p-value.md)**, and it is why "no
significant difference" should never be written as "no difference".

## Sources

- Cumming G, Fidler F, Vaux DL (2007). Error bars in experimental biology. *Journal of Cell Biology* 177(1):7-11. [doi](https://doi.org/10.1083/jcb.200611141)
- Greenland S, et al. (2016). Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350. [doi](https://doi.org/10.1007/s10654-016-0149-3)

<!-- BEGIN crossref:nav -->
---

Previous: [0.6 Estimates, standard errors, and why averaging works](basics-06-estimates-standard-errors-and-why-averaging-works.md) | Next: [0.8 p-values: what they are, the kinds, and how thresholds get chosen](basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
