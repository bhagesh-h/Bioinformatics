# Bernoulli distribution

**In words.** A single yes/no trial that comes out "yes" (1) with probability
$\pi$. Every binary variable is one Bernoulli trial per unit.

**Formula.**

$$\Pr(Y = y) = \pi^{y}(1-\pi)^{1-y},\quad y \in \{0,1\};\qquad \mathbb{E}[Y] = \pi,\quad \operatorname{Var}(Y) = \pi(1-\pi)$$

where $\pi$ (Greek "pi", here a probability, not 3.14159) is the chance of a 1.

**Example.** A cell is a T cell with probability $\pi = 0.3$: $\Pr(Y=1) = 0.3$,
$\Pr(Y=0) = 0.7$, variance $0.3 \times 0.7 = 0.21$.

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 13; modules `F3`, `13`.
