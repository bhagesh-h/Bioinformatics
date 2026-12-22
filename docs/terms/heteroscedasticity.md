# Heteroscedasticity

**In words.** The spread of the outcome (or of the residuals) changes with
the predictor or the mean, instead of being constant.

**Formula.** Constant variance (homoscedasticity) assumes

$$\operatorname{Var}(\varepsilon_i) = \sigma^2 \ \text{for all } i;\quad \text{heteroscedasticity: } \operatorname{Var}(\varepsilon_i) = \sigma_i^2 \ \text{varies}$$

**Example.** Counts with $\operatorname{Var}(Y) = \mu + \phi\mu^2$: a gene with
mean 10 and one with mean 1,000 have very different variances. The log
transform or a GLM handles it.

**Where it appears.** Topics [3](../topics/topic-3-exploratory-data-analysis.md), [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [23](../topics/topic-23-dna-methylation-and-epigenomics.md); modules `03`, `11`, `23`.
