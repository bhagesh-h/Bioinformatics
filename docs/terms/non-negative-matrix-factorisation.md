# Non-negative matrix factorisation

**In words.** Writing a non-negative table (samples by features) as a sum of
a few non-negative parts, such as mutational signatures or cell-type
profiles. Unlike PCA, the parts only add, so they are easy to read.

**Formula.** $\mathbf V \approx \mathbf W\mathbf H$ with all entries of
$\mathbf W$ and $\mathbf H$ non-negative, fitted by minimising
$\|\mathbf V - \mathbf W\mathbf H\|^2$.

**Where it appears.** [Topic 52](../topics/topic-52-trees-forests-embeddings-and-nmf.md); modules `52`, `42`.
