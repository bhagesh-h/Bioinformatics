# Expected value

**In words.** The long-run average of a random variable: the value you would
get by averaging infinitely many draws. It is the population [mean](mean.md).

**Formula.**

$$\mathbb{E}[Y] = \sum_{y} y\,\Pr(Y = y) \ \ \text{(discrete)},\qquad \mathbb{E}[Y] = \int y\,f(y)\,dy \ \ \text{(continuous)}$$

where the sum runs over every possible value $y$, and $f$ is the
[probability density](distribution.md) (the integral $\int$ is the continuous
version of a sum). Two rules used throughout:
$\mathbb{E}[aY + b] = a\,\mathbb{E}[Y] + b$ for constants $a$ and $b$, and
$\mathbb{E}[X + Y] = \mathbb{E}[X] + \mathbb{E}[Y]$ always.

**Example.** A fair die: $\mathbb{E}[Y] = (1+2+3+4+5+6)/6 = 3.5$, a value
the die never shows but its long-run average.

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), eq. (0.10); modules `F2`, `F3`.
