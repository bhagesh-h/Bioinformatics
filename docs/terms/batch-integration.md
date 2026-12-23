# Batch integration

**In words.** Aligning cells or samples from different batches in a shared
space so that the same cell types overlap. Mutual nearest neighbours (MNN)
pairs cells that are each other's closest match across batches and removes the
average shift between them.

**Formula.**

$$\delta_i = \frac{1}{|\mathcal M_i|}\sum_{j \in \mathcal M_i}(x_j - x_i)$$

where $\mathcal M_i$ is the set of mutual nearest neighbours of cell $i$ in
the other batch and $\delta_i$ the estimated batch shift near cell $i$.

**Example.** Offsets (1, 2), (1.2, 1.8), (0.8, 2.2) average to a shift of (1, 2).

**Where it appears.** Topics [19](../topics/topic-19-batch-effects-and-unwanted-variation.md), [21](../topics/topic-21-single-cell-rna-seq-replicated-inference.md), [42](../topics/topic-42-deconvolution-integration-and-zero-inflation.md) eq. (42.3); module `42`.
