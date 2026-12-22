# Zero-inflation

**In words.** More zeros than the count model predicts, as if some zeros came
from a separate process (a gene "switched off", a failed capture). Most zeros
in UMI single-cell data are *not* zero-inflation: the negative binomial
already predicts them from a small mean.

**Formula.** A zero-inflated negative binomial mixes a point mass at zero with
an NB:

$$\Pr(Y = 0) = \pi_0 + (1 - \pi_0)\,\Pr_{\text{NB}}(Y = 0),\qquad \Pr(Y = k) = (1 - \pi_0)\,\Pr_{\text{NB}}(Y = k)\ \ (k > 0)$$

$$\Pr_{\text{NB}}(Y = 0) = \left(\frac{r}{r + \mu}\right)^{r}$$

where $\pi_0$ is the fraction of *extra* zeros and $\Pr_{\text{NB}}$ the
[negative binomial](negative-binomial-distribution.md) probability.

**Example.** A gene with $\mu = 0.5$ and $\phi = 1$ ($r = 1$) already has
$\Pr_{\text{NB}}(0) = 1/1.5 = 0.67$: two thirds zeros with no inflation at all.

**Where it appears.** [Topic 42](../topics/topic-42-deconvolution-integration-and-zero-inflation.md)eqs. (42.4)-(42.5); module `42`.

---

# 5. Estimation: guessing a parameter, and saying how good the guess is

You have one sample and want a population number. This section is about the
recipe you use, the number it gives, and, most importantly, how far off that
number might be.
