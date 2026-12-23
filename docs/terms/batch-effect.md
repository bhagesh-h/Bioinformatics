# Batch effect

**In words.** Systematic differences between groups of samples that were
processed differently (different days, kits, operators, lanes) rather than
differing in biology. If batch lines up with the biological groups, the two
cannot be separated by any analysis.

**Formula.** A measurement as biology plus batch plus noise:

$$y_{ijg} = \alpha_g + \beta_g x_j + \gamma_{ig} + \varepsilon_{ijg}$$

where $\alpha_g$ is feature $g$'s baseline, $\beta_g x_j$ its biological
effect in sample $j$, $\gamma_{ig}$ the shift added by batch $i$, and
$\varepsilon_{ijg}$ noise.

**Picture.** ![Batch effect](../figures/glossary/batch_effect.png)

**Where it appears.** [Topic 19](../topics/topic-19-batch-effects-and-unwanted-variation.md) eq. (19.1); modules `19`, `42`.
