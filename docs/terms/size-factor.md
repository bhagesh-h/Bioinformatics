# Size factor

**In words.** A per-sample scaling number that accounts for sequencing depth
and composition, so counts can be compared across samples. The DESeq2
"median of ratios" method is robust to a few very highly expressed genes.

**Formula.**

$$\hat s_j = \operatorname{median}_g\ \frac{y_{gj}}{\left(\prod_{k=1}^{m} y_{gk}\right)^{1/m}}$$

where the denominator is gene $g$'s geometric mean across the $m$ samples.

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md) eq. (20.2); module `20`.
