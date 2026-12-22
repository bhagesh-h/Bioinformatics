# Poisson distribution

**In words.** The number of events in a fixed window when events happen
independently at a constant average rate: mutations per megabase, reads from
one gene in a *technical* replicate. Its signature is that the variance equals
the mean.

**Formula.**

$$\Pr(Y = k) = \frac{e^{-\lambda}\,\lambda^{k}}{k!},\qquad k = 0, 1, 2, \dots$$

$$\mathbb{E}[Y] = \lambda,\qquad \operatorname{Var}(Y) = \lambda$$

where $\lambda$ ("lambda") is the average number of events, $e \approx 2.718$
is the base of natural logarithms, and $k! = k \times (k-1) \times \dots \times 1$
(with $0! = 1$).

**Example.** A gene averages $\lambda = 4$ reads:
$\Pr(Y = 2) = e^{-4}\,4^2/2! = 0.0183 \times 8 = 0.147$, and
$\Pr(Y = 0) = e^{-4} = 0.018$. Its variance is also 4, so its SD is 2.

**Picture.** ![Poisson](../figures/glossary/poisson.png)

**In code.**

| Python | R |
|---|---|
| `st.poisson.pmf(2, 4)` | `dpois(2, 4)` |
| `rng.poisson(4, size=1000)` | `rpois(1000, 4)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), eq. (0.20), Topics 4, 13; modules `F3`, `04`, `13`.
