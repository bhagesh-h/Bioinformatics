# Appendix B: Identities worth memorising

$$\operatorname{Var}(X) = \mathbb{E}[X^2] - \big(\mathbb{E}[X]\big)^2 \tag{B.1}$$

$$\operatorname{Var}(Y) = \mathbb{E}\big[\operatorname{Var}(Y\mid Z)\big] + \operatorname{Var}\big(\mathbb{E}[Y\mid Z]\big) \tag{B.2}$$

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}
\quad\text{(the pseudoreplication equation)} \tag{B.3}$$

$$\mathrm{DE} = 1+(m-1)\rho \quad\text{- clustering, and inter-gene correlation, inflate variance identically} \tag{B.4}$$

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y},
\qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1} \tag{B.5}$$

$$t^2 = F \ \text{(2 groups)}, \qquad
\text{t-test} = \text{ANOVA} = \text{linear model} \tag{B.6}$$

$$\mathrm{AUC} = \Pr(X_{\text{case}} > X_{\text{control}}) = \frac{U}{n_1n_2}
\quad\text{(Mann-Whitney = ROC)} \tag{B.7}$$

$$\mathbb{E}[\text{posterior mean}] = \lambda\,(\text{data}) + (1-\lambda)(\text{prior}),
\quad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}
\quad\text{(shrinkage = BLUP = empirical Bayes)} \tag{B.8}$$

$$\text{MSE} = \text{bias}^2 + \text{variance}
\quad\text{(why shrinkage helps)} \tag{B.9}$$

$$S(t) = e^{-H(t)}, \qquad h(t) = -\frac{d}{dt}\log S(t) \tag{B.10}$$

$$\text{Bonferroni} \prec \text{Holm} \prec \text{BH}
\quad\text{(increasing power, decreasing strictness of guarantee)} \tag{B.11}$$

$$n \approx \frac{16}{d^2} \ \text{per group}
\quad(\alpha=0.05,\ \text{power}=0.8) \tag{B.12}$$

<!-- BEGIN crossref:nav -->
---

Previous: [Appendix A: Distribution reference sheet](appendix-a-distribution-reference-sheet.md) | Next: [Appendix C: Symbol-to-code dictionary](appendix-c-symbol-to-code-dictionary.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
