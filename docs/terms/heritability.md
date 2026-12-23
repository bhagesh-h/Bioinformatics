# Heritability

**In words.** The share of the variation of a trait in a population that is
explained by genetic differences.

**Formula.**

$$h^2 = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_e^2}$$

where $\sigma_g^2$ is the genetic variance and $\sigma_e^2$ the rest. LD score
regression estimates it from GWAS summary statistics as
$\hat h^2 = (M/N)\times\text{slope}$ (eq. (43.6)).

**Example.** $M = 10^6$ SNPs, $N = 10^5$ people and a slope of 0.03 give
$h^2 = 0.30$.

**Where it appears.** Topics [24](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md), [43](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) eq. (24.3), (43.5)-(43.6); module `43`.
