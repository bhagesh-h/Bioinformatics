# Distance

**In words.** A number saying how different two samples are across all their
measurements. The choice matters: Euclidean distance is dominated by the most
variable features, correlation distance by the pattern.

**Formula.** Euclidean distance between samples $\mathbf{x}$ and $\mathbf{y}$
measured on $G$ features:

$$d(\mathbf{x}, \mathbf{y}) = \sqrt{\sum_{g=1}^{G}(x_g - y_g)^2}$$

where $x_g$ and $y_g$ are the two samples' values of feature $g$.

**Where it appears.** [Topic 18](../topics/topic-18-distances-clustering-and-embeddings.md); module `18`.
