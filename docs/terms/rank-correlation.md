# Rank correlation

**In words.** Correlation computed on the *ranks* of the values instead of the
values themselves (Spearman). It measures whether the relationship is
consistently rising or falling, even if curved, and ignores outliers' size.

**Formula.** Spearman's correlation is the Pearson [correlation](correlation.md)
of the ranks:

$$\rho_S = \operatorname{Cor}\big(\operatorname{rank}(x), \operatorname{rank}(y)\big)$$

where $\operatorname{rank}(x_i)$ is the position of $x_i$ when the $x$ values
are sorted (1 for the smallest).

**Example.** $y = x^3$ for $x = 1, \dots, 10$: Pearson $r \approx 0.93$
(not a straight line), Spearman $\rho_S = 1$ (perfectly increasing).

**In code.**

| Python | R |
|---|---|
| `scipy.stats.spearmanr(x, y).statistic` | `cor(x, y, method = "spearman")` |

**Where it appears.** [Topic 10](../topics/topic-10-correlation-and-dependence.md); module `10`.

---

# 3. Probability: the language of uncertainty

A sample is one of many that could have been drawn. To say how much it can be
trusted we need a way to talk about what *could* have happened. That language
is probability.
