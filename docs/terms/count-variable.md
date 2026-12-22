# Count variable

**In words.** A discrete variable that counts how many times something
happened: reads mapped to a gene, cells of a type, mutations in a genome.
Counts are never negative, and their spread usually grows with their average.

**Formula.** $Y \in \{0, 1, 2, \dots\}$, typically modelled with the
[Poisson](poisson-distribution.md) or [negative binomial](negative-binomial-distribution.md)
distribution, for which

$$\operatorname{Var}(Y) \ \text{increases with}\ \mathbb{E}[Y]$$

where $\mathbb{E}[Y]$ is the [expected value](expected-value.md) (the long-run
average) of $Y$.

**Example.** A gene with 5 reads on average might show 2, 5, 9 across samples;
a gene with 5000 reads on average might show 4600, 5000, 5700. The second
spreads more in absolute terms.

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md), Topics 2, 13, 20; modules `F1`, `02`, `13`, `20`.
