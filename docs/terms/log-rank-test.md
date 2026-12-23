# Log-rank test

**In words.** The standard test that two survival curves differ, comparing
observed and expected numbers of events at every event time.

**Formula.**

$$Z = \frac{\sum_i (d_{1i} - E_{1i})}{\sqrt{\sum_i V_i}},\qquad E_{1i} = d_i\frac{n_{1i}}{n_i}$$

where at event time $i$, $d_i$ events occur among $n_i$ people at risk,
$n_{1i}$ of them in group 1, $d_{1i}$ is the observed number of group-1 events
and $V_i$ its hypergeometric variance (eq. (28.8)).

**Example.** If group 1 holds half of those at risk at every event time but
has 70 of 100 events, $Z$ is large and the curves differ.

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md) eq. (28.8); modules `28a`, `28b`.
