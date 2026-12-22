# Censoring

**In words.** Knowing only that an event had not happened by some time: a
patient still alive when the study ended, or who moved away. Censored times
are real information and must not be dropped.

**Formula.** Each patient contributes an observed time and an indicator:

$$t_i = \min(T_i, C_i),\qquad \delta_i = \mathbb{1}\{T_i \le C_i\}$$

where $T_i$ is the true event time, $C_i$ the censoring time, and
$\delta_i = 1$ if the event was observed.

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md); modules `15`, `28a`, `28b`.
