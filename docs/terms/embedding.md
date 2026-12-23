# Embedding

**In words.** A two-dimensional map (t-SNE, UMAP) that places similar cells
near each other. It preserves *neighbourhoods*, not distances: gaps between
clusters and their sizes on the map mean nothing.

**Formula.** t-SNE chooses map positions $\mathbf{z}_i$ to make map
similarities $q_{ij}$ match data similarities $p_{ij}$:

$$\min_{\mathbf{z}}\ \sum_{i \neq j} p_{ij}\log\frac{p_{ij}}{q_{ij}}$$

which heavily penalises putting data neighbours far apart but barely penalises
putting distant points close, so global geometry is lost.

**Where it appears.** [Topic 18](../topics/topic-18-distances-clustering-and-embeddings.md) eq. (18.14); module `18`.
