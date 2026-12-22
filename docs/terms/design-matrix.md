# Design matrix

**In words.** The table of predictor values fed to a model: one row per
observation, one column per coefficient (including a column of 1s for the
intercept and 0/1 columns for categories).

**Formula.** $\mathbf{X}$ is $n \times p$, and the fitted values are
$\hat{\mathbf{y}} = \mathbf{X}\hat{\boldsymbol\beta}$.

**Example.** Two groups, 3 samples each: column 1 is all 1s; column 2 is
0, 0, 0, 1, 1, 1 (group B). Then $\beta_1$ is the B-minus-A difference.

**Where it appears.** Topics [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [12](../topics/topic-12-anova-factorial-designs-and-contrasts.md), [16](../topics/topic-16-matrix-algebra-for-high-dimensional-biology.md); modules `11`, `12`, `16`.
