# Cross-validation

**In words.** Estimating how well a model will predict new data by repeatedly
fitting it on part of the data and testing it on the part left out.

**Formula.** With $K$ folds, fit on all but fold $k$ and test on fold $k$:

$$\widehat{\text{Err}}_{\text{CV}} = \frac{1}{K}\sum_{k=1}^{K}\text{Err}\big(\hat f^{(-k)},\ \text{fold } k\big)$$

where $\hat f^{(-k)}$ is the model fitted without fold $k$.

**Where it appears.** [Topic 31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md); modules `31`, `C3`.
