# TPM and CPM

**In words.** Ways to rescale read counts: counts per million (CPM) divide by
library size; transcripts per million (TPM) also divide by gene length. They
are useful for plots, but discard the count information that statistical
models need.

**Formula.**

$$\mathrm{CPM}_{gj} = \frac{K_{gj}}{N_j}\times 10^6,\qquad \mathrm{TPM}_{gj} = \frac{K_{gj}/L_g}{\sum_h K_{hj}/L_h}\times 10^6$$

where $K_{gj}$ is the count of gene $g$ in sample $j$, $N_j$ the library size
and $L_g$ the gene's length.

**Example.** 50 reads in a library of 10 million is 5 CPM; the same 5 CPM from
a library of 1 million would be only 5 reads, a much noisier measurement.

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `20`, `21`.
