# E-value (sensitivity analysis)

**In words.** How strongly an unmeasured confounder would have to be
associated with both the exposure and the outcome to explain away an
observed effect.

**Formula.** For an observed risk ratio $\mathrm{RR} > 1$,

$$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR} - 1)}$$

(for $\mathrm{RR} < 1$ use $1/\mathrm{RR}$ first).

**Example.** $\mathrm{RR} = 2$ gives an E-value of 3.41. (Not the same as the
e-value of multiple testing.)

**Where it appears.** [Topic 32](../topics/topic-32-causal-inference-for-observational-bioinformatics.md) eq. (32.8); modules `32`, `C4`.

---

# 11. Prediction

Building a model that predicts well on *new* data is a different goal from
explaining the data you have, and it has its own traps.
