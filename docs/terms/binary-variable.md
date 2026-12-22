# Binary variable

**In words.** A variable with exactly two possible values: alive or dead,
responder or not, mutated or not. By convention coded 1 and 0.

**Formula.** $Y \in \{0, 1\}$, and its average is the proportion of 1s:

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i = \frac{\#\{y_i = 1\}}{n}$$

where $\#\{\cdot\}$ means "the number of cases for which".

**Example.** Responses 1, 0, 1, 1, 0: average $3/5 = 0.6$, so 60% responded.

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md), Topic 13; modules `F1`, `13`.
