# Colocalisation

**In words.** Testing whether two traits (say a disease and a gene's
expression) share the same causal variant at a locus, rather than having
different causal variants that happen to be nearby.

**Formula.** The posterior of a shared variant is

$$\Pr(H_4 \mid \text{data}) \propto p_{12}\sum_j \mathrm{ABF}^{(1)}_j\,\mathrm{ABF}^{(2)}_j$$

where $\mathrm{ABF}^{(1)}_j$ and $\mathrm{ABF}^{(2)}_j$ are variant $j$'s Bayes
factors for the two traits and $p_{12}$ the prior probability that a variant
affects both.

**Example.** Two GWAS towers in the same region can still give high
$\Pr(H_3)$ (distinct variants) when the lead variants are not in strong LD.

**Where it appears.** [Topic 43](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) eq. (43.4); module `43`.

---

# 13. Code: the Python and R you need

Every module is written twice, once in Python and once in R. You do not need to
know either language beforehand: each module explains the lines it uses. These
entries are the ones that come up in every module.
