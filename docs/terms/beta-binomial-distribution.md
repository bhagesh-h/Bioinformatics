# Beta-binomial distribution

**In words.** A binomial whose success probability itself varies from sample
to sample. It is to proportions what the negative binomial is to counts: the
way to allow for biological variation between replicates.

**Formula.** If $\pi \sim \text{Beta}(a, b)$ and $Y \mid \pi \sim \text{Binomial}(n, \pi)$, then

$$\mathbb{E}[Y] = n\bar\pi,\qquad \operatorname{Var}(Y) = n\bar\pi(1-\bar\pi)\big[1 + (n-1)\rho\big],\qquad \bar\pi = \frac{a}{a+b},\ \ \rho = \frac{1}{a+b+1}$$

where $\bar\pi$ is the average success probability and $\rho$ the
[intraclass correlation](intraclass-correlation.md) among the $n$ trials.

**Where it appears.** Topics [13](../topics/topic-13-generalised-linear-models.md), [23](../topics/topic-23-dna-methylation-and-epigenomics.md); modules `13`, `23`.
