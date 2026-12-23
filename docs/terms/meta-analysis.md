# Meta-analysis

**In words.** Combining the estimates of several studies into one summary,
giving precise studies more weight, and measuring how much the studies
disagree (heterogeneity).

**Formula.**

$$\hat\theta_{\text{FE}} = \frac{\sum_i w_i\hat\theta_i}{\sum_i w_i},\quad w_i = \frac{1}{\sigma_i^2},\qquad I^2 = \max\left(0, \frac{Q - (k-1)}{Q}\right)$$

where $\hat\theta_i$ and $\sigma_i$ are study $i$'s estimate and standard error,
$k$ the number of studies and $Q = \sum_i w_i(\hat\theta_i - \hat\theta_{\text{FE}})^2$.

**Example.** Estimates 0.2, 0.5, 0.3 with SEs 0.1, 0.2, 0.1 pool to 0.278
(SE 0.067).

**Where it appears.** [Topic 38](../topics/topic-38-meta-analysis-and-evidence-synthesis.md) eq. (38.1)-(38.6); module `38`.

---

# 9. Many measurements per sample

An omics sample has thousands of measurements. These tools summarise and
compare samples in that high-dimensional space, and they fail in their own
characteristic ways.
