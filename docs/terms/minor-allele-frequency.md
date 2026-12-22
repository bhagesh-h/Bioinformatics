# Minor allele frequency

**In words.** How common the rarer allele is in the population. Rare variants
carry little information per person, so detecting their effects needs very
large samples.

**Formula.** $\mathrm{MAF} = \min(q, 1 - q)$, where $q$ is the frequency of an
allele. Under Hardy-Weinberg equilibrium the genotype frequencies are
$(1-q)^2,\ 2q(1-q),\ q^2$.

**Where it appears.** [Topic 24](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md); module `24`.
