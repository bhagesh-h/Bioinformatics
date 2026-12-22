# AIC and BIC

**In words.** Scores for comparing models fitted to the same data: the fit
(log-likelihood) plus a charge for each parameter. Lower is better. AIC aims
at good predictions; BIC charges more and aims at the true model.

**Formula.** $\text{AIC} = -2\hat\ell + 2k$, $\text{BIC} = -2\hat\ell + k\log n$,
where $\hat\ell$ is the maximised log-likelihood, $k$ the number of
parameters and $n$ the number of observations. In small samples use
$\text{AIC}_c = \text{AIC} + 2k(k+1)/(n-k-1)$.

**Where it appears.** [Topic 48](../topics/topic-48-choosing-a-model-and-ordered-outcomes.md); modules `48`, `51`.
