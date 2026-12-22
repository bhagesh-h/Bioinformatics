# Single-cell data

**In words.** Measurements made on individual cells rather than on a whole
tissue. Each donor contributes many cells, so cells are sub-samples, not
replicates.

**Formula.** Cell $c$ of donor $d$: $y_{g,dc}$, with $d = 1, \dots, D$ donors
and $c = 1, \dots, m_d$ cells. The number of units for a between-condition
comparison is $D$, not $\sum_d m_d$.

**Where it appears.** [Topic 21](../topics/topic-21-single-cell-rna-seq-replicated-inference.md); module `21`.
