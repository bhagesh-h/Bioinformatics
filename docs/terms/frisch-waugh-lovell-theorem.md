# Frisch-Waugh-Lovell theorem

**In words.** The coefficient of one predictor in a multiple regression is
the slope you get by first removing the other predictors from both the
outcome and that predictor, then regressing residual on residual.

**Formula.** With covariate matrix $\mathbf C$ and
$\mathbf H_C = \mathbf C(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$,

$$\hat b = \frac{\tilde{\mathbf x}^\top \tilde{\mathbf y}}{\tilde{\mathbf x}^\top \tilde{\mathbf x}}, \qquad \tilde{\mathbf x} = (\mathbf I - \mathbf H_C)\,\mathbf x, \quad \tilde{\mathbf y} = (\mathbf I - \mathbf H_C)\,\mathbf y,$$

where $\mathbf x$ is the predictor of interest and $\mathbf y$ the outcome.
The slope is exact; the standard error from the short regression uses the
wrong degrees of freedom ($n - 2$ instead of $n - p - 1$).

**Example.** Expression on methylation, adjusting for age, sex, batch and
cell mix: the full model and the residual-on-residual fit both give
$-0.8248$.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md), eq. (53.10); module `53`;
[linear regression](linear-regression.md).
