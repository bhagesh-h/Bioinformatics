# Compositional data

**In words.** Values that are parts of a fixed total, such as proportions of
cell types or of bacterial taxa. Because they must add up to the total, one
part going up forces the others down, even if their true amounts did not
change.

**Formula.** A composition of $D$ parts satisfies

$$p_1 + p_2 + \dots + p_D = 1,\qquad p_k = \frac{c_k}{\sum_{j=1}^{D} c_j}$$

where $c_k$ is the absolute amount of part $k$ and $p_k$ its proportion.

**Example.** Two cell types, 100 and 100 cells: proportions 0.50 and 0.50.
Type 1 doubles to 200 while type 2 stays at 100: proportions become 0.67 and
0.33. Type 2 *looks* like it fell by a third although nothing happened to it.

**Picture.** ![Compositional closure](../figures/glossary/compositional.png)

**Where it appears.** Topics [2](../topics/topic-2-data-structures-and-measurement-scales.md), [22](../topics/topic-22-flow-mass-and-imaging-cytometry.md), [26](../topics/topic-26-microbiome-and-compositional-data.md), [42](../topics/topic-42-deconvolution-integration-and-zero-inflation.md); modules `22`, `26`, `42`.
