# Genetic interaction score

**In words.** How much a double mutant's growth differs from what the two
single mutants predict together. A negative score (sicker than expected)
suggests the genes back each other up; a positive score suggests they work
in the same pathway. The size of the score depends on the reference used
for "together".

**Formula.** With growth relative to wild type $W_a$, $W_b$ and $W_{ab}$,
the multiplicative score is

$$\varepsilon_{ab} = W_{ab} - W_a W_b,$$

and on the log scale $\log W_{ab} - \log W_a - \log W_b$ is the interaction
coefficient of a linear model.

**Example.** $W_a = 0.8$, $W_b = 0.7$, $W_{ab} = 0.35$: $\varepsilon = -0.21$
under the multiplicative reference, $-0.15$ under the additive one.

**Where it appears.** [Topic 12](../topics/topic-12-anova-factorial-designs-and-contrasts.md), eq. (12.4); module `12`; see also
[interaction](interaction.md).
