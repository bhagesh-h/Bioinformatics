# Clustering

**In words.** Grouping samples (or cells) so that members of a group are more
similar to each other than to members of other groups. Clustering *always*
returns groups, even from data with no structure.

**Formula.** $k$-means chooses $K$ group centres $\mathbf{c}_1, \dots, \mathbf{c}_K$ to minimise

$$\sum_{k=1}^{K}\ \sum_{i \in \text{group } k}\big\|\mathbf{x}_i - \mathbf{c}_k\big\|^2$$

where $\|\cdot\|$ is the Euclidean length.

**Picture.** ![Clustering](../figures/glossary/clustering.png)

**Where it appears.** [Topic 18](../topics/topic-18-distances-clustering-and-embeddings.md); modules `18`, `22`.
