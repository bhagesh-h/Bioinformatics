# Knockoff filter

**In words.** A feature-selection method with false discovery rate control:
each real feature is compared with a fake copy that has the same correlations
but no link to the outcome.

**Formula.** With importance $Z_j$ for feature $j$ and $\tilde Z_j$ for its
knockoff, $W_j = Z_j - \tilde Z_j$ and the threshold is

$$\tau = \min\left\{t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha\right\}$$

where $\alpha$ is the target FDR; features with $W_j \ge \tau$ are selected.

**Example.** 12 features above $t$ and 1 below $-t$ give an estimated FDP of
$2/12 = 0.17$, too high for $\alpha = 0.1$.

**Where it appears.** [Topic 36](../topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md) eq. (36.5)-(36.6); module `36`.

---

# 8. Models: describing how an outcome depends on predictors

Tests answer yes/no questions. Models describe *how much* an outcome changes
with each predictor, and they are how every analysis in the applied modules is
actually done.
