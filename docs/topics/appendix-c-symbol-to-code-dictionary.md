# Appendix C: Symbol-to-code dictionary

| Maths | R | Python |
|---|---|---|
| $\bar{y}$, $s^2$ | `mean(y)`, `var(y)` | `y.mean()`, `y.var(ddof=1)` |
| $\Phi(z)$, $\Phi^{-1}(q)$ | `pnorm(z)`, `qnorm(q)` | `scipy.stats.norm.cdf/ppf` |
| $t_{1-\alpha/2,\nu}$ | `qt(1-a/2, nu)` | `scipy.stats.t.ppf(1-a/2, nu)` |
| Eq. (7.3) Welch | `t.test(x, y)` | `scipy.stats.ttest_ind(x, y, equal_var=False)` |
| Eq. (7.6) [Mann-Whitney](../terms/mann-whitney-test.md) | `wilcox.test(x, y)` | `scipy.stats.mannwhitneyu(x, y)` |
| Eq. (8.5) [BH](../terms/benjamini-hochberg.md) | `p.adjust(p, "BH")` | `statsmodels.stats.multitest.multipletests(p,method="fdr_bh")` |
| Eq. (8.4) Holm | `p.adjust(p, "holm")` | `...method="holm"` |
| Eq. (11.2) OLS | `lm(y ~ x)` | `statsmodels.formula.api.ols("y ~ x", d).fit()` |
| Eq. (11.6) partial F | `anova(fit0, fit1)` | `fit1.compare_f_test(fit0)` |
| Eq. (11.11) Cook's D | `cooks.distance(fit)` | `fit.get_influence().cooks_distance` |
| Eq. (5.14) robust SE | `sandwich::vcovHC(fit,"HC3")` | `fit.get_robustcov_results("HC3")` |
| Eq. (13.6) logistic | `glm(y~x, family=binomial)` | `smf.logit("y ~ x", d).fit()` |
| Eq. (13.8) [Poisson](../terms/poisson-distribution.md) + [offset](../terms/offset.md) | `glm(y~x+offset(log(t)), family=poisson)` | `smf.glm(..., offset=np.log(t), family=Poisson())` |
| [NB](../terms/negative-binomial-distribution.md) [GLM](../terms/generalised-linear-model.md) | `MASS::glm.nb(y ~ x)` | `smf.glm(..., family=NegativeBinomial(alpha=phi))` |
| Eq. (14.1) LMM | `nlme::lme(y~x, random=~1\|id)` / `lme4::lmer(y~x+(1\|id))` | `smf.mixedlm("y ~ x", d, groups=d.id).fit()` |
| Eq. (12.3) [contrasts](../terms/contrast.md) | `emmeans::contrast(...)` | `fit.t_test(contrast_matrix)` |
| Eq. (17.2) [PCA](../terms/principal-component-analysis.md) | `prcomp(X, center=TRUE)` | `sklearn.decomposition.PCA()` |
| Eq. (16.6) [SVD](../terms/eigenvalue-and-singular-value.md) | `svd(X)` | `numpy.linalg.svd(X)` |
| Eq. (18.10) [k-means](../terms/k-means-and-silhouette.md) | `kmeans(X, k, nstart=25)` | `sklearn.cluster.KMeans(n_init=25)` |
| Eq. (18.11) silhouette | `cluster::silhouette(cl, d)` | `sklearn.metrics.silhouette_score` |
| Eq. (28.6) [Kaplan-Meier](../terms/kaplan-meier-curve.md) | `survival::survfit(Surv(t,e)~g)` | `lifelines.KaplanMeierFitter` |
| Eq. (28.10) Cox | `survival::coxph(Surv(t,e)~x)` | `lifelines.CoxPHFitter` |
| Eq. (28.11) PH check | `cox.zph(fit)` | `fit.check_assumptions(df)` |
| Eq. (31.5) ridge / [lasso](../terms/lasso-and-ridge-regression.md) | `glmnet::glmnet(x,y,alpha=0/1)` | `sklearn.linear_model.Ridge/Lasso` |
| Eq. (31.8) [AUC](../terms/auc.md) | `pROC::roc(y, s)$auc` | `sklearn.metrics.roc_auc_score` |
| Eq. (29.1) [hypergeometric](../terms/hypergeometric-distribution.md) | `phyper(k-1,K,N-K,n,lower=FALSE)` | `scipy.stats.hypergeom.sf(k-1,N,K,n)` |
| Eq. (4.12) [permutation](../terms/permutation-test.md) | manual / `coin::` | manual with `numpy.random.Generator` |
| [Bootstrap](../terms/bootstrap.md) (5.12) | `boot::boot`, `boot.ci` | `scipy.stats.bootstrap` |
| Seeding | `set.seed(1); RNGkind("L'Ecuyer-CMRG")` | `rng = np.random.default_rng(1)` |

<!-- BEGIN crossref:nav -->
---

Previous: [Appendix B: Identities worth memorising](appendix-b-identities-worth-memorising.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
