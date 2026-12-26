# Deconvolution

**In words.** Estimating the proportions of cell types in a bulk sample from
its expression profile and reference profiles of each cell type.

**Formula.** $\mathbf{y} = \mathbf{S}\mathbf{w} + \boldsymbol\varepsilon$
with $w_k \ge 0$ and $\sum_k w_k = 1$, where $\mathbf{S}$ holds the reference
profiles and $\mathbf{w}$ the proportions.

**Where it appears.** [Topic 42](../topics/topic-42-deconvolution-integration-and-zero-inflation.md) eqs. (42.1)-(42.2); module `42`.
