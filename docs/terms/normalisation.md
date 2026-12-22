# Normalisation

**In words.** Adjusting measurements so that samples are comparable, for
example removing differences in how deeply each sample was sequenced.

**Formula.** Counts per million:

$$\mathrm{CPM}_{gj} = \frac{y_{gj}}{N_j} \times 10^{6}$$

where $y_{gj}$ is the count of gene $g$ in sample $j$ and $N_j$ that sample's
[library size](library-size.md).

**Where it appears.** Topics [19](../topics/topic-19-batch-effects-and-unwanted-variation.md), [20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `19`, `20`.
