# Moran's I

**In words.** A spatially weighted correlation: positive when neighbouring
locations have similar values.

**Formula.**

$$I = \frac{n}{W}\cdot\frac{\sum_i\sum_j w_{ij}(x_i - \bar x)(x_j - \bar x)}{\sum_i (x_i - \bar x)^2},\qquad \mathbb E_0[I] = -\frac{1}{n-1}$$

where $w_{ij}$ are spatial weights (1 for neighbours, 0 otherwise), $W$ their
sum and $n$ the number of locations.

**Example.** Values 1, 2, 3, 4 in a line with neighbouring weights give
$I = 0.33$; a random arrangement gives about $-1/(n-1)$.

**Where it appears.** [Topic 27](../topics/topic-27-spatial-transcriptomics-and-spatial-omics.md) eq. (27.1); module `27`.

---

# 10. Time, and causes

Two kinds of question need extra care: *how long until* something happens, and
*does X cause Y*. Both are easy to get subtly wrong.
