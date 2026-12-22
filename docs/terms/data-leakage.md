# Data leakage

**In words.** Information from the test data sneaking into the model's
training, so the cross-validated performance is too optimistic. The most
damaging kind is choosing features by their association with the outcome
before splitting.

**Formula.** A step is safe only if it is fitted using training rows alone:

$$\hat f^{(-k)} = \text{fit}\big(\text{training rows only}\big) \quad\text{for every step: selection, scaling, imputation, tuning}$$

**Where it appears.** [Topic 31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md); modules `15`, `31`, `C3`.
