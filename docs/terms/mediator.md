# Mediator

**In words.** A variable on the causal path *between* the predictor and the
outcome: the drug lowers cholesterol, which lowers heart attacks. Adjusting
for a mediator removes part of the very effect you want to measure.

**Formula.** When $X$ affects $Y$ partly through $M$,

$$\text{total effect} = \underbrace{\beta_{X}}_{\text{direct}} + \underbrace{\alpha_{M} \cdot \beta_{M}}_{\text{through } M}$$

where $\alpha_M$ is the effect of $X$ on $M$ and $\beta_M$ the effect of $M$
on $Y$.

**Where it appears.** [§0.9](../topics/basics-09-how-statistics-connects-variables.md), Topics 32, 45; modules `F6`, `32`, `45`.
