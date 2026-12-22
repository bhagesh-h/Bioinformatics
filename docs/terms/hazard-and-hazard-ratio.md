# Hazard and hazard ratio

**In words.** The *hazard* is the instantaneous risk of the event at time $t$
among those still at risk. A *hazard ratio* compares two groups: 2 means the
risk is twice as high at every moment.

**Formula.**

$$h(t) = \lim_{\Delta t \to 0}\frac{\Pr(t \le T < t + \Delta t \mid T \ge t)}{\Delta t},\qquad h(t \mid x) = h_0(t)\,e^{\beta x},\quad \mathrm{HR} = e^{\beta}$$

where $h_0(t)$ is the baseline hazard and $\beta$ the Cox model coefficient.

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md); modules `28a`, `28b`.
