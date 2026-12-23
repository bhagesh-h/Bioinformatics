# Pseudobulk

**In words.** Summing the counts of all cells of one type from one donor into a
single sample, which turns single-cell data back into one value per donor and
removes [pseudoreplication](pseudoreplication.md).

**Formula.** $Y_{g,d} = \sum_{c=1}^{m_d} y_{g,dc}$, then analyse $Y_{g,d}$ with
a count model across donors.

**Where it appears.** [Topic 21](../topics/topic-21-single-cell-rna-seq-replicated-inference.md) eq. (21.1); modules `21`, `44`.
