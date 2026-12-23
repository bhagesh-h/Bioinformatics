# Monte Carlo simulation

**In words.** Answering a question about a method by generating many data
sets from a known truth and recording what the method does.

**Formula.** A proportion estimated from $n_{\text{sim}}$ simulated data sets
has Monte Carlo standard error

$$\mathrm{MCSE}(\hat p) = \sqrt{\frac{\hat p(1-\hat p)}{n_{\text{sim}}}}$$

where $\hat p$ is, for example, the fraction of data sets in which a test
rejects.

**Example.** A type I error of 0.05 estimated from 2,000 runs has MCSE
$\sqrt{0.05 \times 0.95/2000} = 0.0049$.

**Where it appears.** [Topic 40](../topics/topic-40-designing-a-simulation-study.md) eq. (40.3)-(40.4); module `40` and
every module that checks a method by simulation.
