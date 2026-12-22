# Sample overlap

**In words.** Two studies that share some of the same people. Their
estimates are then correlated, so pooling them as if they were independent
gives a standard error that is too small and too many false hits.

**Formula.** With $n_s$ shared people in studies of size $n_1$ and $n_2$,
the estimates have correlation about $\rho = n_s / \sqrt{n_1 n_2}$ under the
null, and the pooled estimate with weights $w_k = 1/v_k$ has

$$\operatorname{Var}(\hat\beta_{\text{meta}}) = \frac{w_1^2 v_1 + w_2^2 v_2 + 2\,w_1 w_2\,\rho\,\sqrt{v_1 v_2}}{(w_1 + w_2)^2},$$

where $v_k$ is the squared standard error of study $k$.

**Example.** Two cohorts of 1,000 people that share 400 have $\rho = 0.4$.
Ignoring it, about 10% of null CpGs reach $p < 0.05$; with it, 5%.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md), eq. (53.9); module `53`; see also
[meta-analysis](meta-analysis.md).
