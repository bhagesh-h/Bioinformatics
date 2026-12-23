# Calibration

**In words.** Whether predicted probabilities match observed frequencies:
among patients given a 20% risk, about 20% should have the event.

**Formula.** Regress the outcome on the logit of the prediction:

$$\operatorname{logit}\Pr(Y = 1) = a + b\,\operatorname{logit}(\hat p)$$

where $\hat p$ is the predicted probability; a calibrated model has $a = 0$ and
$b = 1$, and $b < 1$ means predictions are too extreme.

**Example.** Two models with the same AUC can differ in calibration: one with
slope 1.0 and one with slope 0.4 rank patients identically but only the first
gives usable probabilities.

**Where it appears.** [Topic 31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md) eq. (31.9)-(31.11); module `31`.
