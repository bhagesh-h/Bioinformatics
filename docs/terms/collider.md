# Collider

**In words.** A variable that is *caused by* both the predictor and the
outcome. Adjusting for it, or selecting on it, *creates* an association that
was not there.

**Formula.** If $X$ and $Y$ are independent but both raise $S$, then among
units with $S$ selected, $X$ and $Y$ become correlated:

$$\operatorname{Cor}(X, Y) = 0 \quad\text{but}\quad \operatorname{Cor}(X, Y \mid S = s) \neq 0$$

where $\operatorname{Cor}$ is the [correlation](correlation.md).

**Example.** Talent and looks are unrelated in the population, but if a studio
only hires people high on *either*, among its actors the two look negatively
related.

**Where it appears.** [§0.9](../topics/basics-09-how-statistics-connects-variables.md), Topic 32; modules `F6`, `32`, `C4`.
