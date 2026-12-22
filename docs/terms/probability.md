# Probability

**In words.** A number between 0 and 1 saying how often something happens in
the long run if you could repeat the situation forever: 0 never, 1 always,
0.5 half the time.

**Formula.** For an [event](event.md) $A$,

$$\Pr(A) = \lim_{R \to \infty} \frac{\#\{\text{repetitions in which } A \text{ happened}\}}{R}$$

where $R$ is the number of repetitions and "$\lim_{R\to\infty}$" means the
value the fraction settles to as $R$ grows without bound.

**Example.** Flip a fair coin 10 times: maybe 6 heads (0.6). 10,000 times:
about 5,000 (0.50). The fraction settles to $\Pr(\text{heads}) = 0.5$.

**Picture.** ![Long-run frequency](../figures/glossary/probability.png)

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md); module `F2`.
