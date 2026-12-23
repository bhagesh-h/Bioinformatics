# Gene expression and read counts

**In words.** How active a gene is in a sample. In RNA-sequencing it is
measured by counting the sequencing reads that map to the gene, so it arrives
as a [count](count-variable.md), not a continuous measurement.

**Formula.** The read count of gene $g$ in sample $j$ is modelled as

$$Y_{gj} \sim \text{NB}\big(\mu_{gj} = s_j\,q_{gj},\ \phi_g\big)$$

where $q_{gj}$ is the true expression, $s_j$ the sample's
[size factor](size-factor.md), and $\phi_g$ the gene's [dispersion](dispersion.md).

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md) eq. (20.1); modules `20`, `C2`.
