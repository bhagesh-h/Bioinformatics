# Autocorrelation

**In words.** The correlation of a series with itself a few steps later.
Measurements taken in order (in time, along a chromosome) are often alike
when close together, so they carry less information than their number
suggests.

**Formula.** $r_k = \sum_t (y_t - \bar y)(y_{t+k} - \bar y) / \sum_t (y_t - \bar y)^2$;
for an AR(1) series the effective sample size of the mean is
$n(1-\rho)/(1+\rho)$, where $\rho$ is the lag-1 correlation.

**Where it appears.** [Topic 50](../topics/topic-50-time-rhythms-and-hidden-states.md); modules `50`, `C5`.
