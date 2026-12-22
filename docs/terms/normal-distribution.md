# Normal distribution

**In words.** The bell curve. Symmetric around its mean, with thin tails.
Averages of many independent things tend towards it (see the
[central limit theorem](central-limit-theorem.md)), which is why it appears
everywhere even when raw data are not normal.

**Formula.**

$$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y-\mu)^2}{2\sigma^2}\right),\qquad \mathbb{E}[Y] = \mu,\quad \operatorname{Var}(Y) = \sigma^2$$

where $\mu$ is the mean (the centre of the bell), $\sigma$ the
[standard deviation](standard-deviation.md) (its width), $\pi \approx 3.14159$
here, and $\exp(x) = e^{x}$. Written $Y \sim \mathcal{N}(\mu, \sigma^2)$.

**Example.** Mouse weights with $\mu = 24$ g, $\sigma = 2$ g: about 68% lie
in 22-26 g ($\mu \pm \sigma$), 95% in 20-28 g ($\mu \pm 2\sigma$), 99.7% in
18-30 g ($\mu \pm 3\sigma$).

**Picture.** ![Normal distribution](../figures/glossary/normal.png)

**In code.** Note that both languages take the **standard deviation**, not the
variance:

| Python | R |
|---|---|
| `rng.normal(24, 2, size=1000)` | `rnorm(1000, 24, 2)` |
| `st.norm.cdf(26, 24, 2) - st.norm.cdf(22, 24, 2)` | `pnorm(26, 24, 2) - pnorm(22, 24, 2)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 4; modules `F3`, `04`.
