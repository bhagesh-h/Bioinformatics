# Principal component analysis

**In words.** Finding the few directions in which samples differ most, so that
thousands of measurements can be viewed in two or three dimensions. The first
principal component (PC1) is the direction of greatest variation; each later
one is the greatest remaining variation at right angles to the previous ones.

**Formula.** For a centred data matrix $\mathbf{Y}$ ($n$ samples by $G$ features),
the singular value decomposition

$$\mathbf{Y} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$$

gives PC scores $\mathbf{U}\mathbf{D}$ (where each sample sits), loadings
$\mathbf{V}$ (how much each feature contributes), and variance explained by
component $j$ proportional to $d_j^2$, the square of the $j$-th diagonal entry
of $\mathbf{D}$.

**Picture.** ![PCA](../figures/glossary/pca.png)

**In code.**

| Python | R |
|---|---|
| `PCA(n_components=2).fit_transform(Y)` (scikit-learn) | `prcomp(Y)$x[, 1:2]` |

**Where it appears.** [Topic 17](../topics/topic-17-principal-component-analysis.md) eq. (17.1); modules `17`, `19`.
