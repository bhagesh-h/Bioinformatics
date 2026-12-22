# Topic 33: Bayesian reasoning and hierarchical shrinkage

**Notebook:** `33` [Python](../../statsPy/notebooks/core/33_bayesian_and_shrinkage.ipynb) | [R](../../statsR/notebooks/core/33_bayesian_and_shrinkage.Rmd), step 38 of 72 in the [reading order](../guide/reading-order.md).

## The question

With 3 replicates per group and 20,000 genes, each gene alone is uninformative -
but the *ensemble* is not. How do we borrow strength legitimately?

## Key equations

**[Bayes' theorem](../terms/bayes-theorem.md).**

$$p(\theta\mid y) = \frac{p(y\mid\theta)\,p(\theta)}{p(y)}
\ \propto\ \underbrace{L(\theta;y)}_{\text{likelihood}}\ \underbrace{p(\theta)}_{\text{prior}}. \tag{33.1}$$

where $\theta$ is the unknown parameter, $y$ the data, $p(\theta)$ the *prior*
(belief before the data), $p(y \mid \theta) = L(\theta; y)$ the likelihood,
$p(\theta \mid y)$ the *[posterior](../terms/prior-and-posterior.md)* (belief after), $p(y)$ a normalising constant,
and $\propto$ "proportional to".

A **[credible interval](../terms/credible-interval.md)** is a probability statement about $\theta$ given the data -
which is what a [confidence interval](../terms/confidence-interval.md) is often wrongly taken to be.[^morey]

**Conjugate cases worth knowing by heart.**

*[Beta-binomial](../terms/beta-binomial-distribution.md)* ([allele](../terms/allele.md) frequencies, methylation proportions, response rates):

$$\theta\sim\mathrm{Beta}(a,b),\ y\sim\mathrm{Bin}(n,\theta)
\ \Rightarrow\ \theta\mid y \sim \mathrm{Beta}(a+y,\ b+n-y). \tag{33.2}$$

where $\theta$ is a proportion, $\mathrm{Beta}(a, b)$ its prior, $n$ the number
of trials and $y$ the number of successes: the posterior simply adds the
successes to $a$ and the failures to $b$.

The prior acts as $a+b$ pseudo-observations - an intuitive way to calibrate how
informative it is.

*Normal-normal*, which shows [shrinkage](../terms/shrinkage-and-empirical-bayes.md) explicitly. With
$y\mid\theta\sim\mathcal{N}(\theta,\sigma^2)$ and
$\theta\sim\mathcal{N}(\mu_0,\tau^2)$:

$$\theta\mid y \sim \mathcal{N}\big(\lambda y + (1-\lambda)\mu_0,\ \lambda\sigma^2\big),
\qquad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}. \tag{33.3}$$

where $y$ is the observation, $\theta$ the true value, $\sigma^2$ the noise
[variance](../terms/variance.md), $\mu_0$ and $\tau^2$ (tau) the prior mean and variance, and $\lambda$
(lambda) the weight given to the data: near 1 when the data are precise
relative to the prior ($\sigma^2 \ll \tau^2$), near 0 when they are noisy.

![Prior, likelihood, posterior](../figures/topics/t33_prior_posterior.png)

*The same observation $y = 3$ measured noisily (left) or precisely (right): the posterior (blue) moves from the prior toward the data in proportion to the data's precision.*

The posterior mean is a **precision-weighted average** of the data and the prior.
Compare (33.3) with the mixed-model BLUP (14.6) - they are the same formula.
Empirical Bayes, `limma`'s moderated variance (20.6),[^smyth] DESeq2's [dispersion](../terms/dispersion.md)
shrinkage (20.3)[^love] and partial pooling all use this idea.

**Hierarchical model.** The structure that makes borrowing legitimate:

$$y_g \mid \theta_g \sim f(\cdot\mid\theta_g), \qquad
\theta_g \mid \boldsymbol\eta \sim \pi(\cdot\mid\boldsymbol\eta), \qquad
\boldsymbol\eta \sim p(\boldsymbol\eta). \tag{33.4}$$

where $y_g$ are the data of feature $g$, $f$ their [likelihood](../terms/likelihood-and-maximum-likelihood.md), $\theta_g$ the
feature's true value, $\pi(\cdot \mid \boldsymbol\eta)$ the prior describing how
true values vary across features, $\boldsymbol\eta$ (eta) its parameters, and
$p(\boldsymbol\eta)$ a prior on those.

**Empirical Bayes** estimates $\boldsymbol\eta$ from the marginal distribution of
all $G$ features and then plugs it in:

$$\hat{\boldsymbol\eta} = \arg\max_{\boldsymbol\eta} \prod_{g=1}^{G} \int f(y_g \mid \theta_g)\,\pi(\theta_g \mid \boldsymbol\eta)\,d\theta_g \tag{33.4a}$$

where the integral is the probability of feature $g$'s data averaged over all
values its true $\theta_g$ could take under the prior; the product over the
$G$ features is the likelihood of $\boldsymbol\eta$. This understates uncertainty slightly (it
ignores the error in $\hat{\boldsymbol\eta}$), but with $G$ in the thousands that
error is small.

**The local false sign rate** is the posterior probability that the sign of an effect
is wrong. Stephens (2017) argues that it is a better measure of significance than the
local [false discovery rate](../terms/false-discovery-rate.md).[^stephens]

**Why shrinkage wins: the James-Stein result.** For $G \ge 3$ independent normal
means, the [estimator](../terms/estimator.md)

$$\hat\theta^{\mathrm{JS}} = \left(1 - \frac{(G-2)\sigma^2}{\|\mathbf{y}\|^2}\right)\mathbf{y} \tag{33.5}$$

![Shrinkage](../figures/glossary/shrinkage.png)

*Each gene's raw estimate (red) and its shrunken estimate (blue): noisy estimates (top) move furthest toward the centre.*

has a **lower expected total error** than the obvious $\hat\theta = \mathbf{y}$,
for every true $\boldsymbol\theta$. The gain is greatest when the true values lie near
the point to which we shrink.[^srinath] The intuition is (5.1): pulling extreme
estimates toward the centre removes far more variance than it adds [bias](../terms/bias.md). This is
not a Bayesian assumption - it is a theorem about repeated samples. It is about the
*total*: a gene that is truly unusual is pulled in too. Heavy-tailed priors, as in
apeglm, pull such genes less.[^zhu]

**Priors are assumptions, and should be visible.** Prefer weakly informative,
regularising priors (e.g. $\mathcal{N}(0, 2.5^2)$ on standardised logistic
coefficients) over flat priors. In [logistic regression](../terms/logistic-regression-and-odds-ratio.md) such a prior gives an answer even
when one variable separates the two groups completely, where maximum likelihood
fails.[^gelman] Always
run a **prior predictive check**: simulate data from the prior and confirm it
produces biologically possible values.[^gabry]

**Posterior predictive check.** Simulate replicated data from the posterior and
compare a [test statistic](../terms/test-statistic.md) $T$ to the observed value:

$$p_{\text{post}} = \Pr\big(T(\mathbf{y}^{\text{rep}}) \ge T(\mathbf{y}) \mid \mathbf{y}\big). \tag{33.6}$$

Values near 0 or 1 indicate the model cannot reproduce that feature of the data
(e.g. the proportion of zeros, the maximum count). This is the Bayesian analogue
of [residual](../terms/residual.md) diagnostics: it shows *which* feature the model misses.

**[Bayes factors](../terms/bayes-factor.md) and their fragility.**

$$\mathrm{BF}_{10} = \frac{p(y\mid H_1)}{p(y\mid H_0)}. \tag{33.7}$$

where $p(y \mid H)$ is the *marginal likelihood*, the probability of the data
averaged over the prior under hypothesis $H$, and $\mathrm{BF}_{10}$ the Bayes
factor for $H_1$ against $H_0$ ($\mathrm{BF}_{10} = 10$: the data are ten times
more probable under $H_1$).

The marginal likelihood in (33.7) depends on the prior even when the posterior
does not (Lindley's paradox: a diffuse prior under $H_1$ drives
$\mathrm{BF}_{10}$ toward favouring $H_0$, even when the p-value is small[^cousins]). If you report
a Bayes factor, report its sensitivity across prior scales.

**[MCMC](../terms/markov-chain-monte-carlo-mcmc.md) diagnostics.** Run $m$ chains of $n$ draws each and compare the spread
within chains with the spread between them:

$$W = \frac{1}{m}\sum_{c=1}^{m} s_c^2, \qquad B = \frac{n}{m-1}\sum_{c=1}^{m}\big(\bar\theta_c - \bar\theta\big)^2, \qquad
\hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac{1}{n}B}{W}} \tag{33.7a}$$

where $s_c^2$ and $\bar\theta_c$ are the variance and mean of the draws in chain
$c$, $\bar\theta$ the mean over all chains, $W$ the average within-chain
variance and $B$ the between-chain variance (scaled by $n$). If the chains have mixed, they
agree, $B$ is small and $\hat R \approx 1$. Never report a posterior without:
$\hat{R} < 1.01$ (rank-normalised split-$\hat{R}$) and an effective
sample size $> 400$,[^vehtari] zero divergent transitions (for HMC/NUTS), and visual
inspection of trace plots.

## Decision rules

1. Use empirical Bayes shrinkage whenever you have many parallel features and
   few replicates.
2. Report credible intervals as probability statements, and say so; do not call
   them confidence intervals.
3. Make priors explicit, weakly informative, and checked (prior + posterior
   predictive).
4. Check convergence before interpreting anything.

## Why this topic matters

Learn Bayesian estimation as a framework for combining likelihoods with prior information and propagating uncertainty. Hierarchical and empirical-Bayes ideas are already embedded in widely used omics methods through dispersion, variance, and effect-size shrinkage.

### What it covers

- Prior, likelihood, posterior, and posterior predictive distribution.
- Weakly informative, regularizing, and domain-informed priors.
- Credible intervals versus confidence intervals.
- Posterior probabilities and decision thresholds.
- Hierarchical models and partial pooling.
- Empirical Bayes versus fully Bayesian modelling.
- Shrinkage of variances, dispersions, and effects.
- Bayesian model checking and posterior predictive checks.
- Bayes factors and their prior sensitivity.
- Multilevel omics models.
- Computation: optimization, Markov chain [Monte Carlo](../terms/monte-carlo-simulation.md), and variational inference.

### Data to practise on

- Small-sample multi-group expression studies.
- Multi-level donor/tissue measurements.
- [GWAS](../terms/gwas.md) variable-selection problems.
- [Meta-analysis](../terms/meta-analysis.md) across related studies.

### What you should be able to decide

- Choose priors that regularize without silently determining the answer.
- Interpret posterior probabilities without translating them into [p-values](../terms/p-value.md).
- Assess convergence and posterior predictive adequacy.
- Understand when empirical-Bayes borrowing across features improves stability.

## Sources

[^morey]: Morey RD, Hoekstra R, Rouder JN, Lee MD, Wagenmakers EJ (2016). The fallacy of placing confidence in confidence intervals. *Psychonomic Bulletin & Review* 23(1):103-123. [doi](https://doi.org/10.3758/s13423-015-0947-8)
[^smyth]: Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article3. [doi](https://doi.org/10.2202/1544-6115.1027)
[^love]: Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
[^stephens]: Stephens M (2017). False discovery rates: a new deal. *Biostatistics* 18(2):275-294. [doi](https://doi.org/10.1093/biostatistics/kxw041)
[^srinath]: Srinath KP, Venkataramanan R (2018). Cluster-seeking James-Stein estimators. *IEEE Transactions on Information Theory* 64(2):853-874. [doi](https://doi.org/10.1109/TIT.2017.2783543)
[^zhu]: Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
[^gelman]: Gelman A, Jakulin A, Pittau MG, Su YS (2008). A weakly informative default prior distribution for logistic and other regression models. *Annals of Applied Statistics* 2(4):1360-1383. [doi](https://doi.org/10.1214/08-AOAS191)
[^gabry]: Gabry J, Simpson D, Vehtari A, Betancourt M, Gelman A (2019). Visualization in Bayesian workflow. *Journal of the Royal Statistical Society A* 182(2):389-402. [doi](https://doi.org/10.1111/rssa.12378)
[^cousins]: Cousins RD (2017). The Jeffreys-Lindley paradox and discovery criteria in high energy physics. *Synthese* 194:395-432. [doi](https://doi.org/10.1007/s11229-014-0525-z)
[^vehtari]: Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner PC (2021). Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC. *Bayesian Analysis* 16(2):667-718. [doi](https://doi.org/10.1214/20-BA1221)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 32: Causal inference for observational bioinformatics](topic-32-causal-inference-for-observational-bioinformatics.md) | Next: [Topic 34: Model diagnostics and sensitivity analysis](topic-34-model-diagnostics-and-sensitivity-analysis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
