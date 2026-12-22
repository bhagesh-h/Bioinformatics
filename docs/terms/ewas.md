# EWAS

**In words.** An epigenome-wide association study: one regression per CpG
site of methylation on an exposure, adjusted for age, sex, batch and cell
mix, followed by multiple-testing control, replication and enrichment.

**Formula.** $M_{ij} = \beta_{0j} + \beta_{1j}x_i + \boldsymbol\gamma_j^\top\mathbf c_i + \varepsilon_{ij}$
for CpG $j$ and person $i$, with exposure $x_i$ and covariates $\mathbf c_i$.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md); module `53`.
