# Sensitivity and specificity

**In words.** Sensitivity is the fraction of true cases a test flags;
specificity the fraction of non-cases it clears. The ROC curve plots
sensitivity against $1 -$ specificity over all thresholds; its area is the AUC.

**Formula.**

$$\text{sensitivity} = \frac{\mathrm{TP}}{\mathrm{TP} + \mathrm{FN}},\qquad \text{specificity} = \frac{\mathrm{TN}}{\mathrm{TN} + \mathrm{FP}}$$

where TP, FN, TN and FP count true positives, false negatives, true negatives
and false positives.

**Example.** 90 of 100 cases flagged and 950 of 1,000 non-cases cleared:
sensitivity 0.90, specificity 0.95. With 1% prevalence most positives are
still false (Bayes' theorem).

**Where it appears.** [Part 0](../topics/basics-01-what-statistics-is-actually-for.md) and Topic 31; modules `F2`, `31`.
