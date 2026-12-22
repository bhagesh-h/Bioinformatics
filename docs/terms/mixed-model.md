# Mixed model

**In words.** A model with *random effects*: extra terms that let each unit
(mouse, patient, batch) have its own baseline, drawn from a common
distribution. It is how you analyse repeated or clustered measurements without
pseudoreplication.

**Formula.**

$$y_{ij} = \beta_0 + \beta_1 x_{ij} + b_i + \varepsilon_{ij},\qquad b_i \sim \mathcal{N}(0, \sigma_b^2),\quad \varepsilon_{ij} \sim \mathcal{N}(0, \sigma_e^2)$$

where $b_i$ is unit $i$'s random deviation from the overall baseline,
$\sigma_b^2$ the between-unit variance and $\sigma_e^2$ the within-unit
variance.

**Picture.** ![Mixed model](../figures/glossary/mixed_model.png)

**Where it appears.** [Topic 14](../topics/topic-14-mixed-multilevel-and-repeated-measures-models.md); modules `14`, `21`.
