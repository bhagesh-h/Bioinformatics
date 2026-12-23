# Overfitting

**In words.** A model that learns the noise in its training data as well as
the signal, so it looks excellent on that data and performs badly on new data.

**Formula.** Expected prediction error at a new point splits into

$$\mathbb{E}\big[(Y - \hat f(x))^2\big] = \underbrace{\sigma^2}_{\text{noise}} + \underbrace{\operatorname{Bias}^2}_{\text{underfitting}} + \underbrace{\operatorname{Var}\big[\hat f(x)\big]}_{\text{overfitting}}$$

where $\hat f$ is the fitted model; more flexible models trade bias for variance.

**Picture.** ![Overfitting](../figures/glossary/overfitting.png)

**Where it appears.** [Topic 31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md) eq. (31.2); module `31`.
