# GWAS

**In words.** A genome-wide association study: testing each of millions of
variants for association with a trait, one at a time. The conventional
threshold $5 \times 10^{-8}$ is a Bonferroni correction for about one million
independent tests.

**Formula.** For each variant, $y_i = \beta_0 + \beta\,G_i + \text{covariates} + \varepsilon_i$,
tested for $\beta \neq 0$.

**Where it appears.** [Topic 24](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md); modules `24`, `43`.
