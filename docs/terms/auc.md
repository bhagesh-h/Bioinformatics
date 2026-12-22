# AUC

**In words.** The area under the ROC curve: the probability that the model
scores a randomly chosen positive case higher than a randomly chosen negative
one. 0.5 is a coin flip, 1.0 perfect.

**Formula.**

$$\mathrm{AUC} = \Pr\big(\text{score}_{+} > \text{score}_{-}\big)$$

which equals the [Mann-Whitney](mann-whitney-test.md) $U$ divided by
$n_{+}n_{-}$.

**Where it appears.** [Topic 31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md); modules `07`, `31`.
