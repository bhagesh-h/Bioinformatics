# Beta distribution

**In words.** A distribution for values between 0 and 1, such as proportions
and methylation levels. Its two shape numbers can make it flat, bell-shaped,
U-shaped or skewed.

**Formula.**

$$f(y) = \frac{y^{a-1}(1-y)^{b-1}}{B(a,b)},\ 0 < y < 1;\qquad \mathbb{E}[Y] = \frac{a}{a+b},\quad \operatorname{Var}(Y) = \frac{ab}{(a+b)^2(a+b+1)}$$

where $a > 0$ and $b > 0$ are two shape numbers (think of $a$ as "pseudo-successes"
and $b$ as "pseudo-failures"), and $B(a,b) = \frac{\Gamma(a)\Gamma(b)}{\Gamma(a+b)}$
is the constant that makes the area 1.

**Example.** $a = 8$, $b = 2$: mean 0.8, a methylation level centred near 80%.

**Picture.** ![Beta](../figures/glossary/beta.png)

**Where it appears.** Topics [23](../topics/topic-23-dna-methylation-and-epigenomics.md), [33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md); modules `23`, `33`.
