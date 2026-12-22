# Simple random sample

**In words.** A sample in which every unit of the population had the same
chance of being picked, independently of the others. It is what makes a
sample representative *on average*.

**Formula.** Each of the $\binom{N}{n}$ possible samples of size $n$ is equally
likely:

$$\Pr(\text{any particular sample}) = \frac{1}{\binom{N}{n}},\qquad \binom{N}{n} = \frac{N!}{n!\,(N-n)!}$$

where $\binom{N}{n}$ ("$N$ choose $n$") counts the ways to pick $n$ units out of
$N$, and $N! = N \times (N-1) \times \dots \times 1$.

**Example.** From $N = 6$ mice choose $n = 2$: there are
$\binom{6}{2} = 15$ possible pairs, each picked with probability $1/15$.

**In code.**

| Python | R |
|---|---|
| `rng.choice(6, size=2, replace=False)` | `sample(6, size = 2)` |

**Where it appears.** [§0.3](../topics/basics-03-populations-and-samples.md); module `F1`.
