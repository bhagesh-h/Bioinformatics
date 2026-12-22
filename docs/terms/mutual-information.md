# Mutual information

**In words.** How much knowing one variable tells you about another. Unlike
correlation, it detects any kind of dependence, including curved ones.

**Formula.** $I(X;Y) = \sum_{x,y} p(x,y)\log_2 \frac{p(x,y)}{p(x)p(y)}$; it is 0
only if $X$ and $Y$ are independent.

**Where it appears.** [Topic 51](../topics/topic-51-mixtures-the-em-algorithm-and-information.md); modules `51`, `30`.
