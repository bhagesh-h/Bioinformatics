# Kaplan-Meier curve

**In words.** The standard estimate of the fraction of patients still
event-free over time, which uses censored patients correctly.

**Formula.**

$$\hat S(t) = \prod_{t_k \le t}\left(1 - \frac{d_k}{n_k}\right)$$

where $t_k$ are the distinct event times, $d_k$ the number of events at
$t_k$, and $n_k$ the number still at risk just before $t_k$.

**Picture.** ![Kaplan-Meier](../figures/glossary/kaplan_meier.png)

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md); modules `28a`, `28b`.
