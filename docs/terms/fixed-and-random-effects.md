# Fixed and random effects

**In words.** A fixed effect is a parameter estimated for its own sake
(treatment, dose). A random effect treats levels of a grouping factor (mouse,
donor, batch, study) as a sample from a population and estimates their
spread instead of each level separately.

**Formula.** A random-intercept model:

$$y_{ij} = \beta_0 + \beta_1 x_{ij} + u_i + \varepsilon_{ij},\qquad u_i \sim \mathcal N(0, \tau^2),\ \varepsilon_{ij} \sim \mathcal N(0, \sigma^2)$$

where $\beta_0, \beta_1$ are fixed effects, $u_i$ the random effect of group
$i$ and $\tau^2$ its variance.

**Example.** Twenty cells from each of 6 mice: the mouse is a random effect,
the treatment a fixed effect; the treatment is tested against the
mouse-to-mouse variation, not the cell-to-cell variation.

**Where it appears.** Topics [14](../topics/topic-14-mixed-multilevel-and-repeated-measures-models.md), [38](../topics/topic-38-meta-analysis-and-evidence-synthesis.md); modules `14`, `21`, `38`, `C1`.
