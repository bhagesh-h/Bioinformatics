# PERMANOVA

**In words.** A test of whether groups differ, computed from a distance matrix
and assessed by shuffling group labels. It reacts to differences in spread as
well as in centre.

**Formula.**

$$F = \frac{\mathrm{SS}_{\text{between}}/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)},\qquad \mathrm{SS}_{\text{total}} = \frac{1}{N}\sum_{i<j} d_{ij}^2$$

where $a$ is the number of groups, $N$ the number of samples and $d_{ij}$ the
distance between samples $i$ and $j$; the p-value comes from label
permutations.

**Example.** Two groups with the same centre but different spread can give a
significant PERMANOVA; a dispersion test (PERMDISP) reveals why.

**Where it appears.** [Topic 26](../topics/topic-26-microbiome-and-compositional-data.md) eq. (26.6); module `26`.
