# Epigenetic drift

**In words.** The slow random change of methylation with age, different in
every person and every cell. Because methylation levels are bounded by 0
and 1, random change also moves the average level of CpGs that start near
the bounds, which is enough for a clock to predict age.

**Formula.** One random step per year, kept between 0 and 1:

$$x_j(k) = \min\big(1, \max\big(0,\ x_j(k-1) + \varepsilon_{jk}\big)\big), \qquad \varepsilon_{jk} \sim N(0, \sigma^2),$$

where $x_j(k)$ is feature $j$ after $k$ years.

**Example.** An elastic net trained on 1,000 features that only drift at
random, from a shared starting point, predicted age with correlation about
0.96 to 0.98; without the bounds at 0 and 1 it could not predict age at all.

**Where it appears.** [Topic 59](../topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md), eq. (59.1); module `59`; see also
[age acceleration](age-acceleration.md).
