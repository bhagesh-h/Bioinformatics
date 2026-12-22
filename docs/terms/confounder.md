# Confounder

**In words.** A variable that causes *both* the predictor and the outcome. If
you ignore it, the predictor appears to affect the outcome even when it does
not. Adjusting for a confounder removes this false association.

**Formula.** With a confounder $C$ that affects predictor $X$ and outcome $Y$,
the unadjusted slope is biased:

$$\hat\beta_{X,\text{unadjusted}} \approx \beta_X + \beta_C \cdot \gamma$$

where $\beta_X$ is the true effect of $X$ on $Y$, $\beta_C$ the effect of $C$
on $Y$, and $\gamma$ how strongly $C$ predicts $X$ (the slope of $X$ on $C$).

**Example.** Older patients are more likely to receive a drug ($\gamma > 0$)
and more likely to die ($\beta_C > 0$). Even if the drug does nothing
($\beta_X = 0$), drug users die more often.

**Picture.** ![Confounder, mediator, collider](../figures/glossary/causal_roles.png)

**Where it appears.** [§0.9](../topics/basics-09-how-statistics-connects-variables.md), Topic 32; modules `F6`, `32`, `C4`.
