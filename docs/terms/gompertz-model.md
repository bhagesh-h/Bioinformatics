# Gompertz model

**In words.** A survival model in which the hazard of death grows
exponentially with time or age, the usual shape of adult mortality. Mortality
clocks use it to turn risk into years.

**Formula.** $h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta}e^{\gamma t}$,
so $P(T \le t) = 1 - \exp[-e^{\mathbf x^\top\boldsymbol\beta}(e^{\gamma t} - 1)/\gamma]$,
where $\gamma$ is the growth rate of the hazard.

**Where it appears.** [Topic 54](../topics/topic-54-aging-clocks-and-mortality-scores.md); module `54`.
