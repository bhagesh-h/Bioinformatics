# Binomial distribution

**In words.** The number of "yes" results in $n$ independent Bernoulli trials
that all have the same probability $\pi$. The number of T cells among 10
cells, the number of methylated reads among 30.

**Formula.**

$$\Pr(Y = k) = \binom{n}{k}\,\pi^{k}\,(1-\pi)^{\,n-k},\qquad k = 0, 1, \dots, n$$

$$\mathbb{E}[Y] = n\pi,\qquad \operatorname{Var}(Y) = n\pi(1-\pi)$$

where $n$ is the number of trials, $k$ the number of successes,
$\binom{n}{k} = \frac{n!}{k!\,(n-k)!}$ the number of ways to choose which $k$
trials succeed, and $\pi$ the chance of success on each trial.

**Example.** $n = 10$ cells, $\pi = 0.3$:
$\Pr(Y = 3) = \binom{10}{3}(0.3)^3(0.7)^7 = 120 \times 0.027 \times 0.0824 = 0.267$.
On average $10 \times 0.3 = 3$ T cells, with variance $2.1$.

**Picture.** ![Binomial](../figures/glossary/binomial.png)

**In code.**

| Python | R |
|---|---|
| `st.binom.pmf(3, 10, 0.3)` | `dbinom(3, 10, 0.3)` |
| `rng.binomial(10, 0.3, size=1000)` | `rbinom(1000, 10, 0.3)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topics 4, 13, 23; modules `F3`, `04`, `23`.
