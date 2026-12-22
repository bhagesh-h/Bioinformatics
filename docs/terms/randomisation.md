# Randomisation

**In words.** Assigning treatment by chance. It is the only design that
guarantees the groups differ, on average, *only* in the treatment, so a
difference in outcome can be attributed to it.

**Formula.** With random assignment $A$ independent of everything else,

$$\mathbb{E}[Y \mid A = 1] - \mathbb{E}[Y \mid A = 0] = \mathbb{E}[Y(1) - Y(0)]$$

where $Y(1)$ and $Y(0)$ are each unit's outcomes with and without treatment.

**Where it appears.** Topics [1](../topics/topic-1-statistical-thinking-for-biological-experiments.md), [32](../topics/topic-32-causal-inference-for-observational-bioinformatics.md); modules `01`, `32`.
