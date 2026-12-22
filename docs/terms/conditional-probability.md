# Conditional probability

**In words.** The chance of $A$ *given that you already know* $B$ happened. It
is almost never the same as the chance of $B$ given $A$.

**Formula.**

$$\Pr(A \mid B) = \frac{\Pr(A \text{ and } B)}{\Pr(B)}$$

where the vertical bar $\mid$ is read "given".

**Example.** 1% of people have a disease; a test detects 90% of cases and
falsely flags 5% of healthy people. $\Pr(\text{positive} \mid \text{disease}) = 0.9$,
but $\Pr(\text{disease} \mid \text{positive}) = \frac{0.01 \times 0.9}{0.01 \times 0.9 + 0.99 \times 0.05} \approx 0.15$.

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), eqs. (0.8)-(0.9); module `F2`.
