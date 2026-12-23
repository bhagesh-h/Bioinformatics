# Conformal prediction

**In words.** A way to turn any prediction model into prediction intervals or
sets with guaranteed average coverage, using a held-out calibration set.

**Formula.** With calibration scores $s_1, \dots, s_n$ (for example absolute
residuals),

$$\hat q = \text{the } \big\lceil (n+1)(1-\alpha)\big\rceil\text{-th smallest } s_i,\qquad \Pr\big(y_{\text{new}} \in \hat f(x_{\text{new}}) \pm \hat q\big) \ge 1 - \alpha$$

where $\alpha$ is the allowed miss rate; the guarantee needs the new case to be
exchangeable with the calibration cases.

**Example.** Nine residuals and $\alpha = 0.2$: $\lceil 10 \times 0.8\rceil = 8$,
so $\hat q$ is the 8th smallest residual.

**Where it appears.** [Topic 39](../topics/topic-39-conformal-prediction-and-distribution-free-uncertainty.md) eq. (39.1)-(39.6); module `39`.

---

# 12. The assays: bioinformatics vocabulary

The applied modules analyse real kinds of data. These are the words those
data come with.
