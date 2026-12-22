# Bootstrap

**In words.** A way to get a standard error or interval for almost any
statistic, even one with no formula: resample your own data *with replacement*
many times, recompute the statistic each time, and look at its spread.

**Formula.** For $B$ resamples $y^{*(1)}, \dots, y^{*(B)}$, each made by
drawing $n$ values from $y_1, \dots, y_n$ with replacement,

$$\widehat{\operatorname{SE}}_{\text{boot}} = \operatorname{SD}\big(T^{*(1)}, \dots, T^{*(B)}\big),\qquad T^{*(b)} = t\big(y^{*(b)}\big)$$

where $t(\cdot)$ is the statistic (median, correlation, ...) and $T^{*(b)}$
its value on resample $b$.

**Example.** Resampling 60 skewed values 4000 times gives the standard error
of the median, which has no simple formula.

**Where it appears.** [Topic 5](../topics/topic-5-estimation-effect-sizes-and-confidence-intervals.md); modules `F4`, `05`.
