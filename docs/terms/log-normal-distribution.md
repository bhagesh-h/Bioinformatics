# Log-normal distribution

**In words.** A variable whose *logarithm* is normal. It is right-skewed,
always positive, and arises when many small effects *multiply*: concentrations,
expression levels, cell sizes.

**Formula.** If $\log Y \sim \mathcal{N}(\mu, \sigma^2)$ then

$$f(y) = \frac{1}{y\,\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(\ln y - \mu)^2}{2\sigma^2}\right),\ y > 0;\qquad \text{median} = e^{\mu},\quad \mathbb{E}[Y] = e^{\mu + \sigma^2/2}$$

where $\mu$ and $\sigma$ are the mean and SD **of the log**, not of $Y$, and
$\ln$ is the natural logarithm.

**Example.** $\mu = 0$, $\sigma = 0.9$: median $e^0 = 1$ but mean
$e^{0.405} = 1.50$. The long right tail pulls the mean up.

**Picture.** ![Log-normal](../figures/glossary/lognormal.png)

**In code.**

| Python | R |
|---|---|
| `rng.lognormal(0, 0.9, size=1000)` | `rlnorm(1000, 0, 0.9)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 4; modules `F3`, `40`.
