# Power

**In words.** The probability that a study detects an effect that is really
there. It grows with the effect size and with the number of independent units,
and falls with noise.

**Formula.** $\text{power} = 1 - \beta$. For comparing two means with $n$ per
group, standardised effect $d$, and a two-sided test at level $\alpha$,

$$\text{power} \approx \Phi\!\left(d\sqrt{\tfrac{n}{2}} - z_{1-\alpha/2}\right)$$

where $\Phi$ is the standard normal cdf and $z_{1-\alpha/2} = 1.96$ for
$\alpha = 0.05$.

**Example.** $d = 0.5$, $n = 64$ per group: $\Phi(0.5 \times 5.66 - 1.96) = \Phi(0.87) = 0.81$.

**Picture.** ![Power](../figures/glossary/power.png)

**Where it appears.** [§0.8](../topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md), Topic 9; modules `F5`, `09`, `44`.
