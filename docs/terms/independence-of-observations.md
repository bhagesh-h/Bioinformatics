# Independence of observations

**In words.** Two measurements are independent if knowing one tells you
nothing about the other. Most formulas in this course assume it, and biology
breaks it constantly: cells from the same mouse, repeated measures on one
patient, samples processed in the same batch.

**Formula.** Observations $y_i$ and $y_k$ are independent when their joint
behaviour factorises; in particular their covariance is zero:

$$\operatorname{Cov}(y_i, y_k) = 0 \quad\text{for } i \neq k$$

where $\operatorname{Cov}$ is the [covariance](covariance.md).

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), Topic 1; modules `F2`, `F4`, `01`.
