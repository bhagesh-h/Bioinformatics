# Unit of replication

**In words.** The level at which your measurements are *genuinely independent*
of each other. It is the thing whose number you are allowed to call $n$.
Everything below it (cells within a mouse, reads within a sample) is a
sub-sample, not a replicate.

**Formula.** When measurements are nested inside units, the precision of the
overall average is

$$\operatorname{Var}(\bar{y}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}$$

where $\sigma_b^2$ is the [variance](variance.md) *between* units, $\sigma_e^2$
the variance *within* a unit, $n$ the number of units and $m$ the number of
measurements per unit. Increasing $m$ only shrinks the second term: the first
term, and so the precision, is limited by $n$.

**Example.** $\sigma_b^2 = 4$, $\sigma_e^2 = 9$, $n = 3$ mice. With $m = 4$
cells each: $4/3 + 9/12 = 2.08$. With $m = 1000$ cells each:
$4/3 + 9/3000 = 1.34$. Imaging 250 times more cells barely helps; a fourth
mouse ($n=4$, $m = 4$) gives $1 + 0.56 = 1.56$.

**Picture.** ![Unit of replication](../figures/glossary/unit_of_replication.png)

**Where it appears.** [Topic 1](../topics/topic-1-statistical-thinking-for-biological-experiments.md) eq. (1.5); modules `F1`, `01`, `21`.
