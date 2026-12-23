# Topic 43: Fine-mapping, colocalisation, and heritability

**Notebook:** `43` [Python](../../statsPy/notebooks/bioinformatics/43_advanced_statistical_genetics.ipynb) | [R](../../statsR/notebooks/bioinformatics/43_advanced_statistical_genetics.Rmd), step 69 of 74 in the [reading order](../guide/reading-order.md).

## The question

Topic 24 found associated loci. Which variant is causal, does it act through
the trait you care about, and how much of the trait is genetic at all?

A famous case: the strongest signal for obesity lies inside of the gene *FTO*, but this piece of
DNA is connected to another gene, *IRX3*, far away.[^smemo][^clauss] The nearest gene was not the
answer.

## Key equations

**Approximate [Bayes factors](../terms/bayes-factor.md)**[^wakefield]**.** For a variant with effect estimate $\hat\beta$
and [standard error](../terms/standard-error.md) $s$, under a prior $\beta \sim N(0, W)$,

$$\text{ABF} = \sqrt{\frac{s^2}{s^2 + W}}\ \exp\!\left(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\right). \tag{43.1}$$

where $W$ is the prior [variance](../terms/variance.md) of true effects (how large causal effects
typically are) and ABF the Bayes factor for "this variant has an effect"
against "it has none": the first factor penalises the vague alternative, the
exponential rewards a large $z^2 = \hat\beta^2/s^2$.

**[Posterior](../terms/prior-and-posterior.md) inclusion probability** under a single-causal-variant assumption:

$$\text{PIP}_j = \frac{\text{ABF}_j}{\sum_{k \in \text{locus}} \text{ABF}_k}. \tag{43.2}$$

where $\text{ABF}_j$ is the approximate Bayes factor (43.1) of variant $j$
and the sum runs over all variants in the locus.

**[Credible set](../terms/fine-mapping-and-credible-set.md).** Sort PIPs descending and take the smallest set with

$$\sum_{j \in \mathcal{C}} \text{PIP}_j \ge 0.95. \tag{43.3}$$

where $\mathcal{C}$ is the credible set, $\text{PIP}_j$ the posterior inclusion
probability (43.2) of variant $j$, and the locus is the set of candidate
variants in the region.

![Fine-mapping a locus](../figures/topics/t43_finemap.png)

*Top: association [p-values](../terms/p-value.md) coloured by LD with the causal variant; several variants are nearly as significant. Bottom: posterior inclusion probabilities and the 95% credible set.*

A 95% credible set of 40 variants in tight [LD](../terms/linkage-disequilibrium.md) is an honest answer, and far more
useful than naming the lead [SNP](../terms/snp.md). The single-causal assumption is the weak point;
methods such as FINEMAP[^finemap] and SuSiE[^susie] relax it to several. In the simulation of
Module 43, the set of a single-cause method contained both of two causes in only 20% of the
studies. Fine-mapping of 14 regions gave small sets in about half of them;[^maller] a review
compares the methods.[^schaid]

**[Colocalisation](../terms/colocalisation.md)** [^coloc] asks whether two traits share a causal variant at a locus,
enumerating five hypotheses (neither, one only, the other only, both with
distinct variants, both with a shared variant) and computing

$$\Pr(H_4 \mid \text{data}) \propto \sum_{j} \text{ABF}_j^{(1)}\,\text{ABF}_j^{(2)}\,p_{12}. \tag{43.4}$$

where $H_4$ is the hypothesis that both traits share one causal variant,
$\text{ABF}_j^{(1)}$ and $\text{ABF}_j^{(2)}$ are variant $j$'s Bayes factors for
the two traits, and $p_{12}$ the prior probability that a variant is causal for
both.

High $\Pr(H_4)$ supports a shared variant. Three limits: two *different* causes in very strong LD
also give a high $\Pr(H_4)$, because the data cannot tell them apart; a small study of one trait
gives $H_1$ or $H_2$, which is missing evidence and not evidence against sharing; and the method
assumes one cause per trait, so combine it with SuSiE if there may be more.[^wallace]

**LD score regression.**[^ldsc] Under polygenicity, the expected association
[chi-square](../terms/chi-square-distribution.md) at variant $j$ grows with its LD score $\ell_j = \sum_k r_{jk}^2$:

$$\mathbb{E}[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + 1 + Na, \tag{43.5}$$

so the **slope** estimates [heritability](../terms/heritability.md)

$$\hat h^2 = \frac{M}{N} \times \text{slope}, \tag{43.6}$$

where $\chi^2_j$ is the association chi-square of variant $j$ (its $z^2$),
$N$ the [GWAS](../terms/gwas.md) sample size, $M$ the number of variants, $h^2$ the SNP
heritability, $\ell_j$ the LD score (how many variants $j$ tags), and $a$ a
term for [confounding](../terms/confounder.md) such as residual population structure.

The **intercept** above 1 estimates confounding such as residual population
structure. This is the key separation: genomic inflation $\lambda$ cannot tell
polygenicity from confounding, and (43.5) can.

**Mendelian [randomisation](../terms/randomisation.md) with invalid instruments.** IVW (24.9) assumes every
instrument is valid. Relaxations:

$$\hat\beta_j = \beta_0 + \beta\,\hat\gamma_j + \epsilon_j \quad \text{(MR-Egger)}, \tag{43.7}$$

(Bowden et al. 2015[^egger])

where $\hat\gamma_j$ is instrument $j$'s estimated effect on the exposure,
$\hat\beta_j$ its estimated effect on the outcome, $\beta$ the causal effect of
exposure on outcome, $\epsilon_j$ noise, and the intercept $\beta_0$ the average
direct (pleiotropic) effect of the instruments on the outcome. $\beta_0 \ne 0$
indicates directional pleiotropy, and the slope remains consistent under the
InSIDE condition (pleiotropic effects independent of instrument strength). The weighted median is
consistent if over half the weight comes from valid instruments;[^median] the mode-based
[estimator](../terms/estimator.md) needs only that valid instruments form the largest cluster. These
assumptions are ordered from strong to weak and the estimators from precise to
imprecise, so report all of them and compare.

**Winner's curse.** An effect estimated in the same data that selected it is
[biased](../terms/bias.md) away from the null by roughly

$$\mathbb{E}[\hat\beta \mid |\hat\beta| > c] \approx \beta + s\,\frac{\phi(c/s - \beta/s)}{1 - \Phi(c/s - \beta/s)}, \tag{43.8}$$

where $\beta$ is the true effect, $\hat\beta$ its estimate with standard error
$s$, $c$ the significance threshold on the effect scale ($c \approx 5.45\,s$ at
$p = 5 \times 10^{-8}$), and $\phi$ and $\Phi$ the [standard normal](../terms/standard-normal-and-z-score.md) density and
cdf. The fraction is the mean of a normal curve cut off below $c$; it is
large when $\beta$ is close to $c$, the typical case in underpowered GWAS.

This is the winner's curse.[^zhong] In 39 GWAS that reported their sample sizes well, 457 of 707
loci replicated; after the correction, 458 were expected.[^palmer] It is why discovery
[effect sizes](../terms/effect-size.md) shrink in replication and why PRS weights
from discovery data [over-fit](../terms/overfitting.md).

## Decision rules

1. Report credible sets, not lead SNPs.
2. Use the LDSC intercept, not $\lambda$, to argue that inflation is polygenic.
3. Report IVW with Egger, weighted median and mode. Agreement is better evidence than a single
   estimator, but no proof: all can be wrong together.
4. Estimate PRS weights in data disjoint from both discovery and evaluation.

## Why this topic matters

**The decision it supports:** Separate causal variants from LD partners.

**What goes wrong without it:** Lead SNP taken as causal.

## Sources

[^smemo]: Smemo S, et al. (2014). Obesity-associated variants within FTO form long-range functional connections with IRX3. *Nature* 507(7492):371-375. [doi](https://doi.org/10.1038/nature13138)
[^clauss]: Claussnitzer M, et al. (2015). FTO obesity variant circuitry and adipocyte browning in humans. *New England Journal of Medicine* 373(10):895-907. [doi](https://doi.org/10.1056/NEJMoa1502214)
[^wakefield]: Wakefield J (2009). Bayes factors for genome-wide association studies: comparison with P-values. *Genetic Epidemiology* 33(1):79-86. [doi](https://doi.org/10.1002/gepi.20359)
[^finemap]: Benner C, et al. (2016). FINEMAP: efficient variable selection using summary data from genome-wide association studies. *Bioinformatics* 32(10):1493-1501. [doi](https://doi.org/10.1093/bioinformatics/btw018)
[^susie]: Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable selection in regression, with application to genetic fine mapping. *Journal of the Royal Statistical Society B* 82(5):1273-1300. [doi](https://doi.org/10.1111/rssb.12388)
[^maller]: Maller JB, et al. (2012). Bayesian refinement of association signals for 14 loci in 3 common diseases. *Nature Genetics* 44(12):1294-1301. [doi](https://doi.org/10.1038/ng.2435)
[^schaid]: Schaid DJ, Chen W, Larson NB (2018). From genome-wide associations to candidate causal variants by statistical fine-mapping. *Nature Reviews Genetics* 19(8):491-504. [doi](https://doi.org/10.1038/s41576-018-0016-z)
[^coloc]: Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genetics* 10(5):e1004383. [doi](https://doi.org/10.1371/journal.pgen.1004383)
[^wallace]: Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genetics* 17(9):e1009440. [doi](https://doi.org/10.1371/journal.pgen.1009440)
[^ldsc]: Bulik-Sullivan BK, et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics* 47(3):291-295. [doi](https://doi.org/10.1038/ng.3211)
[^egger]: Bowden J, Davey Smith G, Burgess S (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *International Journal of Epidemiology* 44(2):512-525. [doi](https://doi.org/10.1093/ije/dyv080)
[^median]: Bowden J, Davey Smith G, Haycock PC, Burgess S (2016). Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genetic Epidemiology* 40(4):304-314. [doi](https://doi.org/10.1002/gepi.21965)
[^zhong]: Zhong H, Prentice RL (2008). Bias-reduced estimators and confidence intervals for odds ratios in genome-wide association studies. *Biostatistics* 9(4):621-634. [doi](https://doi.org/10.1093/biostatistics/kxn001)
[^palmer]: Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 42: Deconvolution, integration, and zero-inflation](topic-42-deconvolution-integration-and-zero-inflation.md) | Next: [Topic 56: Instruments, mediation and heritability](topic-56-instruments-mediation-and-heritability.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
