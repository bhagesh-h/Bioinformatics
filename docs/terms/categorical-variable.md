# Categorical variable

**In words.** A variable whose values are labels with no order: cell type,
genotype, tissue, batch. Also called *nominal*.

**Formula.** $Y \in \{c_1, c_2, \dots, c_K\}$, a set of $K$ labels. In a
model it is represented by $K-1$ indicator (0/1) variables:

$$x_{ik} = \mathbb{1}\{y_i = c_k\},\qquad k = 2,\dots,K$$

where $\mathbb{1}\{\cdot\}$ is 1 when the statement inside is true and 0
otherwise, and category $c_1$ is the *reference* that the others are
compared with.

**Example.** Cell type in {T cell, B cell, monocyte}: two indicators,
"is B cell" and "is monocyte"; a T cell has both equal to 0.

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md), Topics 2, 12; modules `F1`, `02`, `12`.
