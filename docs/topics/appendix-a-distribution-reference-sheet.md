# Appendix A: Distribution reference sheet

| Distribution | Support | PMF / PDF | Mean | [Variance](../terms/variance.md) | Bioinformatics use |
|---|---|---|---|---|---|
| [Bernoulli](../terms/bernoulli-distribution.md)$(\pi)$ | $\{0,1\}$ | $\pi^y(1-\pi)^{1-y}$ | $\pi$ | $\pi(1-\pi)$ | Mutation present/absent |
| [Binomial](../terms/binomial-distribution.md)$(N,\pi)$ | $\{0..N\}$ | $\binom{N}{y}\pi^y(1-\pi)^{N-y}$ | $N\pi$ | $N\pi(1-\pi)$ | [Allele](../terms/allele.md) counts, methylated reads |
| [Beta-binomial](../terms/beta-binomial-distribution.md) | $\{0..N\}$ | see (23.2) | $N\pi$ | $N\pi(1-\pi)[1+(N-1)\rho]$ | [Overdispersed](../terms/overdispersion.md) bisulfite counts |
| [Poisson](../terms/poisson-distribution.md)$(\lambda)$ | $\{0,1,..\}$ | $\lambda^ye^{-\lambda}/y!$ | $\lambda$ | $\lambda$ | Technical read counts |
| Neg. binomial$(\mu,\phi)$ | $\{0,1,..\}$ | (4.8) | $\mu$ | $\mu+\phi\mu^2$ | RNA-seq, [scRNA-seq](../terms/single-cell-data.md), cluster counts |
| [Multinomial](../terms/multinomial-distribution.md)$(N,\mathbf{p})$ | simplex counts | $N!\prod p_d^{y_d}/y_d!$ | $Np_d$ | $Np_d(1-p_d)$ | Microbiome, cell-type counts |
| Dirichlet-multinomial | simplex counts | - | $Np_d$ | overdispersed | Microbiome with variability |
| Normal$(\mu,\sigma^2)$ | $\mathbb{R}$ | $\frac{1}{\sigma\sqrt{2\pi}}e^{-(y-\mu)^2/2\sigma^2}$ | $\mu$ | $\sigma^2$ | Log intensities, [M-values](../terms/beta-value-and-m-value.md) |
| [Log-normal](../terms/log-normal-distribution.md) | $(0,\infty)$ | - | $e^{\mu+\sigma^2/2}$ | $(e^{\sigma^2}-1)e^{2\mu+\sigma^2}$ | Raw intensities, concentrations |
| Beta$(a,b)$ | $(0,1)$ | $\frac{y^{a-1}(1-y)^{b-1}}{B(a,b)}$ | $\frac{a}{a+b}$ | $\frac{ab}{(a+b)^2(a+b+1)}$ | Methylation beta values |
| Gamma$(k,\vartheta)$ | $(0,\infty)$ | - | $k\vartheta$ | $k\vartheta^2$ | Positive continuous, [NB](../terms/negative-binomial-distribution.md) mixing |
| Exponential$(\lambda)$ | $(0,\infty)$ | $\lambda e^{-\lambda y}$ | $1/\lambda$ | $1/\lambda^2$ | Constant-hazard survival |
| Weibull$(k,\lambda)$ | $(0,\infty)$ | - | $\lambda\Gamma(1+1/k)$ | - | Parametric survival |
| $\chi^2_\nu$ | $(0,\infty)$ | - | $\nu$ | $2\nu$ | LRT, variance tests |
| $t_\nu$ | $\mathbb{R}$ | - | $0\ (\nu>1)$ | $\frac{\nu}{\nu-2}\ (\nu>2)$ | Small-sample inference |
| $F_{d_1,d_2}$ | $(0,\infty)$ | - | $\frac{d_2}{d_2-2}$ | - | [ANOVA](../terms/anova.md), QL tests |

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 46: Model interpretation and pretrained models](topic-46-model-interpretation-and-pretrained-models.md) | Next: [Appendix B: Identities worth memorising](appendix-b-identities-worth-memorising.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
