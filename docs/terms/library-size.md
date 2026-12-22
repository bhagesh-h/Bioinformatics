# Library size

**In words.** The total number of reads sequenced for a sample. A sample
sequenced twice as deeply has roughly twice the count for every gene, which
says nothing about biology.

**Formula.** $N_j = \sum_{g} y_{gj}$, the sum of all gene counts in sample $j$.

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `02`, `20`.
