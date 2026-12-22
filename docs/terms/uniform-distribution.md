# Uniform distribution

**In words.** Every value in a range is equally likely. Its most important
use in this course: **p-values of true null hypotheses are uniform** between 0
and 1.

**Formula.**

$$f(y) = \frac{1}{b - a}\ \ \text{for } a \le y \le b,\qquad \mathbb{E}[Y] = \frac{a+b}{2},\quad \operatorname{Var}(Y) = \frac{(b-a)^2}{12}$$

where $a$ and $b$ are the lowest and highest possible values.

**Example.** Uniform on $[0, 1]$: mean 0.5, and $\Pr(Y \le 0.05) = 0.05$,
which is exactly why a true null gives $p < 0.05$ five percent of the time.

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 6, eq. (6.2); modules `F3`, `06`.
