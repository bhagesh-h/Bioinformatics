# eQTM and mQTL

**In words.** Two ways of linking methylation to other molecules. An
**eQTM** (expression quantitative trait methylation) is a CpG whose
methylation is associated with the expression of a nearby gene. An **mQTL**
(methylation quantitative trait locus) is a genetic variant associated with
the methylation of a CpG. mQTLs are used as instruments in Mendelian
randomisation of methylation on disease.

**Formula.** An eQTM is a regression of expression $E_i$ on methylation $M_i$
for person $i$, adjusted for covariates $\mathbf c_i$:
$E_i = a + b\,M_i + \boldsymbol\gamma^\top \mathbf c_i + \varepsilon_i$; "cis"
means the CpG lies near the gene (often within 100 kb of its start). An mQTL
regresses $M_i$ on the genotype count $G_i \in \{0, 1, 2\}$.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md), eq. (53.10); module `53`;
[instrumental variables and Mendelian randomisation](instrumental-variable-and-mendelian-randomisation.md).
