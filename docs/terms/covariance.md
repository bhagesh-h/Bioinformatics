# Covariance

**In words.** How two variables move together. Positive when large values of
one go with large values of the other, negative when they go opposite ways,
near zero when there is no linear pattern. Its size depends on the units, which
makes it hard to read on its own.

**Formula.**

$$s_{xy} = \frac{1}{n-1}\sum_{i=1}^{n}(x_i - \bar{x})(y_i - \bar{y}),\qquad \operatorname{Cov}(X,Y) = \mathbb{E}\big[(X-\mu_X)(Y-\mu_Y)\big]$$

where $x_i - \bar x$ and $y_i - \bar y$ are each unit's distances from the two
means: their product is positive when both are above (or both below) average.

**Example.** $x = 1, 2, 3$, $y = 2, 4, 6$: means 2 and 4; products
$(-1)(-2) + 0 + (1)(2) = 4$; divided by 2 gives $s_{xy} = 2$.

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), Topic 10; modules `F2`, `10`.
