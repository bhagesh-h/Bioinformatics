# Standard normal and z-score

**In words.** The normal distribution with mean 0 and standard deviation 1.
Any value can be expressed as a *z-score*: how many standard deviations it
lies above or below the mean. This puts different measurements on a common
scale.

**Formula.**

$$z = \frac{y - \mu}{\sigma},\qquad Z \sim \mathcal{N}(0, 1),\qquad \Phi(z) = \Pr(Z \le z)$$

where $\Phi$ (capital "phi") is the standard normal cdf. Two values you will
see constantly: $\Phi(1.96) = 0.975$ and $\Phi(-1.96) = 0.025$, so 95% of a
standard normal lies within $\pm 1.96$.

**Example.** A 28 g mouse when $\mu = 24$, $\sigma = 2$: $z = 2$, heavier than
$\Phi(2) = 97.7\%$ of mice.

**Picture.** ![Standard normal and z-score](../figures/glossary/zscore.png)

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), §0.7, Topic 4; modules `F3`, `F5`.
