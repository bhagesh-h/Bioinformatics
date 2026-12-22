# Bayes' theorem

**In words.** The rule for turning $\Pr(B \mid A)$ into $\Pr(A \mid B)$. It
explains why a positive test for a rare disease is usually a false alarm, and
why a small p-value does not mean the hypothesis is probably false.

**Formula.**

$$\Pr(A \mid B) = \frac{\Pr(B \mid A)\,\Pr(A)}{\Pr(B)}$$

where $\Pr(A)$ is the *prior* (how likely $A$ was before seeing $B$) and
$\Pr(A \mid B)$ the *posterior* (how likely it is after).

**Example.** The disease example above, written with Bayes: prior 0.01,
$\Pr(\text{positive}) = 0.0585$, posterior $0.009/0.0585 \approx 0.15$.

**Picture.** ![Bayes' theorem](../figures/glossary/bayes.png)

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), Topic 33; modules `F2`, `33`.
