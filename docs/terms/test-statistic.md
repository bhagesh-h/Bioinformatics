# Test statistic

**In words.** A single number that measures how far the data are from what
the null predicts, scaled by how much it would vary by chance. Large values
are surprising under the null.

**Formula.** Most have the shape "signal divided by noise":

$$T = \frac{\text{estimate} - \text{value under } H_0}{\text{standard error of the estimate}}$$

**Example.** Difference 2 g with standard error 0.8 g: $T = 2.5$.

**Where it appears.** [§0.8](../topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md), Topic 6; modules `F5`, `06`.
