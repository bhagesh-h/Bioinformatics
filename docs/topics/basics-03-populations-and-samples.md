# 0.3 Populations and samples

**Notebook:** `F1` [Python](../../statsPy/notebooks/foundations/F1_variables_populations_samples.ipynb) | [R](../../statsR/notebooks/foundations/F1_variables_populations_samples.Rmd), step 1 of 74 in the [reading order](../guide/reading-order.md).

The **[population](../terms/population.md)** is everything you want to draw a
conclusion about: all laboratory mice of this strain, all patients with this
tumour subtype, all cells in this tissue. It is usually infinite, hypothetical,
and unobservable. If it has $N$ [units](../terms/unit.md) with values $Y_1, \dots, Y_N$, its [mean](../terms/mean.md) is

$$\mu = \frac{1}{N}\sum_{k=1}^{N} Y_k \tag{0.4}$$

where $\mu$ (Greek "mu") is the **population mean**, $N$ the population size,
and $Y_k$ the value of population unit $k$. Compare eq. (0.1): same recipe, but
over *everyone*, not just the $n$ you measured.

The **[sample](../terms/sample.md)** is what you actually measured: $n$ units,
with $n$ usually tiny compared with $N$.

A number describing the population is a **[parameter](../terms/parameter.md)**.
It is fixed, unknown, and what you would like to know. A number computed from
your sample is a **[statistic](../terms/statistic.md)** (or an
**[estimate](../terms/estimate.md)**). It is known, and it varies from sample
to sample.

The convention throughout this course, and in essentially all of statistics:

| | Population (unknown, fixed) | Sample (known, varies) |
|---|---|---|
| Mean | $\mu$ ("mu"), eq. (0.4) | $\bar{y}$ ("y-bar"), eq. (0.1) |
| [Standard deviation](../terms/standard-deviation.md) | $\sigma$ ("sigma") | $s$ |
| Proportion | $\pi$ | $\hat{\pi}$ ("pi-hat") |
| Any parameter | $\theta$ ("theta") | $\hat{\theta}$ ("theta-hat") |

The standard deviation is defined in §0.4. **Greek letters are truth; Latin
letters and hats are guesses.** That one rule makes most statistical notation
readable.

## Random sampling, and what it buys you

A **[simple random sample](../terms/simple-random-sample.md)** means every
member of the population had an equal chance of being picked, independently of
the others. This is the assumption that licenses the leap from sample to
population. It is also almost never literally true in biology: you used the
mice the facility sent, the patients who consented at your hospital.

The practical question is never "was this a perfect random sample?" (no) but
"is the way it departed from random *related to what I am measuring*?" If your
control mice came from one cage and your treated mice from another, the
departure is related to the comparison, and your experiment is compromised. If
they were randomly assigned across cages, it is not. That difference is the
subject of Topic 1, and the reason
**[randomisation](../terms/randomisation.md)** is worth more than any analysis
method.

## The bit everyone finds surprising

> Precision depends almost entirely on the **size of your sample**, not on what
> fraction of the population it represents.

A sample of 1,000 people tells you about as much about the United States (330
million) as about Iceland (400 thousand). Your intuition says the second should
be far more precise because it covers a much larger share. It is not. What
matters is $n$, not $n/N$. This is why "we sequenced 90% of the cells in the
sample" is not the reassurance it sounds like: if those cells all came from
three patients, your $n$ is three. §0.6 proves this with a formula, eq. (0.32),
once the tools to do so exist.

## Sources

- Bradley VC, et al. (2021). Unrepresentative big surveys significantly overestimated US vaccine uptake. *Nature* 600:695-700. [doi](https://doi.org/10.1038/s41586-021-04198-4)
- Lazic SE, Clarke-Williams CJ, Munafo MR (2018). What exactly is 'N' in cell culture and animal experiments? *PLoS Biology* 16(4):e2005282. [doi](https://doi.org/10.1371/journal.pbio.2005282)

<!-- BEGIN crossref:nav -->
---

Previous: [0.2 Variables: the things you measure](basics-02-variables-the-things-you-measure.md) | Next: [0.4 Probability from scratch](basics-04-probability-from-scratch.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
