# Variably methylated position

**In words.** A CpG whose methylation becomes more variable between people
with age, whether or not its average changes. A differentially methylated
position (DMP) changes its mean; a variably methylated position (VMP)
changes its spread. A test of the mean misses VMPs, so they need a test of
the variance, such as Breusch-Pagan.

**Formula.** The residual variance is modelled as a function of age, for
example $\operatorname{SD}(\beta \mid \text{age}) = s_0 + s_1\,\text{age}$,
and $H_0\!: s_1 = 0$ is tested with the [Breusch-Pagan test](breusch-pagan-test.md).

**Example.** Of 100 simulated VMPs, a regression on age found almost none
and Breusch-Pagan found all of them.

**Where it appears.** [Topic 59](../topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md), eq. (59.4); module `59`.
