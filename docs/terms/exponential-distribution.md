# Exponential distribution

**In words.** The waiting time until an event that happens at a constant rate:
time to relapse when the risk does not change with time. It has no memory: if
you have waited 5 years, the chance of the event in the next year is the same
as at the start.

**Formula.**

$$f(y) = \lambda e^{-\lambda y},\ y \ge 0;\qquad \Pr(Y > t) = e^{-\lambda t};\qquad \mathbb{E}[Y] = \frac{1}{\lambda},\quad \operatorname{Var}(Y) = \frac{1}{\lambda^2}$$

where $\lambda$ is the event rate (events per unit time) and $t$ a time.

**Example.** A relapse rate of $\lambda = 0.1$ per year: average wait 10 years;
chance of no relapse by year 5 is $e^{-0.5} = 0.61$.

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md); modules `28a`, `28b`, `45`.
