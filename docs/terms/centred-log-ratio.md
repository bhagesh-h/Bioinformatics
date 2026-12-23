# Centred log-ratio

**In words.** A transformation for compositional data (shares of a total):
each part is compared with the geometric mean of all parts, so the result no
longer depends on the arbitrary total.

**Formula.**

$$\operatorname{clr}(\mathbf x)_d = \log\frac{x_d}{g(\mathbf x)},\qquad g(\mathbf x) = \Big(\prod_{d=1}^{D} x_d\Big)^{1/D}$$

where $x_d$ is part $d$ of a composition with $D$ parts. The Aitchison
distance is the Euclidean distance between clr vectors.

**Example.** $(10, 20, 40)$ has $g = 20$ and clr $(-0.69, 0, 0.69)$; doubling
every value leaves the clr unchanged.

**Where it appears.** [Topic 26](../topics/topic-26-microbiome-and-compositional-data.md) eq. (26.2); module `26`.
