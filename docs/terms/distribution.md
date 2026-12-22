# Distribution

**In words.** A complete description of how likely each value of a random
variable is. For a discrete variable it is a list of probabilities (a
*probability mass function*, pmf). For a continuous variable it is a curve
whose area over a range gives the probability of landing in that range (a
*probability density function*, pdf). Either way it can be summarised by the
*cumulative distribution function* (cdf): the chance of being at or below a
value.

**Formula.**

$$\text{pmf: } p(y) = \Pr(Y = y),\quad \sum_y p(y) = 1 \qquad\qquad \text{pdf: } f(y) \ge 0,\quad \int f(y)\,dy = 1$$

$$\Pr(a \le Y \le b) = \int_a^b f(y)\,dy,\qquad \text{cdf: } F(y) = \Pr(Y \le y)$$

where $y$ is a possible value, $a$ and $b$ are the ends of a range, and $\int_a^b$
means "the area under the curve between $a$ and $b$".

**Picture.** ![pmf, pdf and cdf](../figures/glossary/distribution.png)

**In code.** Both languages follow the same four-part naming pattern, shown
here for the normal distribution:

| What you want | Python (`scipy.stats as st`) | R |
|---|---|---|
| density / probability at a value | `st.norm.pdf(y, mu, sd)` | `dnorm(y, mu, sd)` |
| cumulative probability (cdf) | `st.norm.cdf(y, mu, sd)` | `pnorm(y, mu, sd)` |
| value with a given cumulative probability | `st.norm.ppf(q, mu, sd)` | `qnorm(q, mu, sd)` |
| random draws | `rng.normal(mu, sd, n)` | `rnorm(n, mu, sd)` |

In R the first letter is the job (`d`ensity, `p`robability, `q`uantile,
`r`andom) and the rest is the distribution (`norm`, `binom`, `pois`,
`nbinom`, ...).

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 4; modules `F3`, `04`.
