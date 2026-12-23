# Design effect

**In words.** The factor by which clustering inflates the variance of an
average compared with the same number of independent observations. Divide
your apparent sample size by it to get the effective one.

**Formula.**

$$\mathrm{DE} = 1 + (m - 1)\rho$$

where $m$ is the number of measurements per unit and $\rho$ the
[ICC](intraclass-correlation.md).

**Example.** $m = 100$ cells per donor, $\rho = 0.05$: DE $= 5.95$, so 1000
cells carry the information of about 168.

**Where it appears.** [Topic 1](../topics/topic-1-statistical-thinking-for-biological-experiments.md) eq. (1.8); modules `01`, `09`, `14`.
