# Polygenic score

**In words.** A person's predicted genetic predisposition, adding up many
variants each weighted by its estimated effect.

**Formula.**

$$\mathrm{PGS}_i = \sum_{j=1}^{m}\hat\beta_j\,g_{ij}$$

where $\hat\beta_j$ is the GWAS effect of variant $j$ and $g_{ij}$ the number of
effect alleles person $i$ carries.

**Example.** A score evaluated on the same people used to estimate the
$\hat\beta_j$ looks far more predictive than on independent people.

**Where it appears.** [Topic 24](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md) eq. (24.8); module `24`.
