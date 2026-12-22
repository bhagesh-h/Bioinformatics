# UMI

**In words.** A Unique Molecular Identifier: a short random barcode attached
to each original RNA molecule before amplification, so that PCR copies can be
collapsed and each molecule counted once.

**Formula.** The count for a gene in a cell is the number of *distinct* UMIs:
$y_{gc} = \#\{\text{distinct UMI barcodes mapped to gene } g \text{ in cell } c\}$.

**Where it appears.** Topics [21](../topics/topic-21-single-cell-rna-seq-replicated-inference.md), [42](../topics/topic-42-deconvolution-integration-and-zero-inflation.md); modules `21`, `42`.
