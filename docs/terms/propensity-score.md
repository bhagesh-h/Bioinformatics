# Propensity score

**In words.** The probability that a unit received treatment, given its
characteristics. Weighting or matching on it can balance measured confounders
in observational data (but never unmeasured ones).

**Formula.** $e(x) = \Pr(A = 1 \mid X = x)$; inverse-probability weights are
$w_i = 1/e(x_i)$ for treated and $1/(1 - e(x_i))$ for untreated units.

**Where it appears.** [Topic 32](../topics/topic-32-causal-inference-for-observational-bioinformatics.md); modules `32`, `45`.
