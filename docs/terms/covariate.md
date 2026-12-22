# Covariate

**In words.** A predictor you include not because it is the question but
because it also affects the outcome, such as age or sex. Adjusting for it can
make an estimate more precise, or remove a bias, or (if chosen badly)
create one.

**Formula.** A model with a predictor of interest $X$ and a covariate $Z$:

$$\mathbb{E}[Y] = \beta_0 + \beta_1 X + \beta_2 Z$$

where $\beta_1$ is the effect of $X$ holding $Z$ fixed, $\beta_2$ the effect of
$Z$, and $\beta_0$ the value when both are 0.

**Where it appears.** [§0.9](../topics/basics-09-how-statistics-connects-variables.md), Topics 11, 32; modules `F6`, `11`, `32`.
