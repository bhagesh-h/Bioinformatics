# Topic 24: Genotypes, GWAS, and statistical genetics

**Notebook:** `24` [Python](../../statsPy/notebooks/bioinformatics/24_gwas_association.ipynb) | [R](../../statsR/notebooks/bioinformatics/24_gwas_association.Rmd), step 53 of 72 in the [reading order](../guide/reading-order.md).

## The question

A million variants, [population structure](../terms/population-structure.md), relatedness, and linkage
disequilibrium. What makes an association real?[^gwas1]

## Key equations

**Additive model.** Code the [genotype](../terms/genotype.md) as [allele](../terms/allele.md) dosage $g \in \{0,1,2\}$:

$$\mathbb{E}[y_i \mid g_i] = \beta_0 + \beta_g g_i + \mathbf{z}_i^\top\boldsymbol\gamma. \tag{24.1}$$

where $y_i$ is the phenotype of person $i$, $g_i$ the number of copies of the
effect allele they carry, $\beta_g$ the change in mean phenotype per copy,
$\mathbf{z}_i$ [covariates](../terms/covariate.md) (age, sex, ancestry PCs) and $\boldsymbol\gamma$
(gamma) their coefficients.

$\beta_g$ is the per-allele effect. The additive coding has good [power](../terms/power.md) even when
the true model is dominant or recessive, which is why it is the default; test
non-additive models only with a reason.

**Hardy-Weinberg equilibrium** as a QC filter. With allele frequency $p$, the
expected genotype counts are $n p^2, 2np(1-p), n(1-p)^2$, and

$$X^2_{\mathrm{HWE}} = \sum_{k} \frac{(O_k - E_k)^2}{E_k} \ \sim\ \chi^2_1. \tag{24.2}$$

where $k$ runs over the three genotype classes, $O_k$ and $E_k$ are the
observed and expected counts, and $\chi^2_1$ the [chi-squared distribution](../terms/chi-square-distribution.md) with
1 degree of freedom (3 classes, minus 1 for the fixed total, minus 1 for
estimating $p$).

Strong HWE deviation in *controls* usually indicates genotyping error. Apply it
to controls only - a real disease association can cause HWE deviation in cases.

**Population structure.** Ancestry creates allele-frequency differences
correlated with phenotype, producing [confounding](../terms/confounder.md) at genome-wide scale. Two
standard fixes:

*Principal components of the genotype matrix* added as covariates in (24.1),
usually the top 10.

*Linear [mixed model](../terms/mixed-model.md) with a genetic relationship matrix*
$\mathbf{K} = \frac{1}{m}\tilde{\mathbf{G}}\tilde{\mathbf{G}}^\top$, where
$\tilde{\mathbf{G}}$ is the $n \times m$ matrix of standardised genotypes of $n$
people at $m$ [SNPs](../terms/snp.md), so $K_{ik}$ is how genetically similar persons $i$ and $k$
are. It handles both structure and cryptic relatedness:

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{u} + \boldsymbol\varepsilon, \qquad
\mathbf{u}\sim\mathcal{N}(\mathbf{0},\sigma_g^2\mathbf{K}). \tag{24.3}$$

where $\mathbf{X}$ holds the SNP being tested plus covariates, $\mathbf{u}$ the
polygenic background effect of each person, $\sigma_g^2$ the genetic [variance](../terms/variance.md),
$\sigma_e^2$ the [residual](../terms/residual.md) variance of $\boldsymbol\varepsilon$, and
$h^2_{\mathrm{SNP}}$ the SNP [heritability](../terms/heritability.md).

The SNP heritability follows directly:
$h^2_{\mathrm{SNP}} = \sigma_g^2/(\sigma_g^2+\sigma_e^2)$.

**Genomic inflation factor.** Under the null, the median of a $\chi^2_1$ is
$0.4549$, so

$$\lambda_{\mathrm{GC}} = \frac{\operatorname{median}(\chi^2_{\text{obs}})}{0.4549}. \tag{24.4}$$

![Manhattan and Q-Q plots](../figures/topics/t24_manhattan_qq.png)

*Each dot is a SNP; three loci pass the genome-wide line. In the Q-Q plot, the bulk follows the diagonal ($\lambda_{GC}$ near 1) and only true signals lift off at the end.*

$\lambda \approx 1$ means calibrated. $\lambda > 1.05$ suggests residual
structure - **but** polygenic traits genuinely inflate $\lambda$ with large $n$,
so use [LD](../terms/linkage-disequilibrium.md) score regression to separate polygenicity (slope) from confounding
(intercept). A QQ plot of $-\log_{10}p$ is the visual version.

**Genome-wide significance.** The conventional threshold

$$\alpha_{\mathrm{GW}} = 5\times 10^{-8} \approx \frac{0.05}{10^6} \tag{24.5}$$

is a [Bonferroni correction](../terms/bonferroni-correction.md) for the ~1 million effectively independent common
variants in European-ancestry LD structure. It is not universal: denser
sequencing data and other ancestries need a stricter threshold.

**Linkage disequilibrium.** For alleles $A$ and $B$:

$$D = p_{AB} - p_A p_B, \qquad r^2 = \frac{D^2}{p_A(1-p_A)p_B(1-p_B)}. \tag{24.6}$$

where $p_A$ and $p_B$ are the frequencies of alleles $A$ and $B$ at two
nearby SNPs, $p_{AB}$ the frequency of chromosomes carrying both, $D$ the
*linkage disequilibrium* coefficient (0 if the two alleles occur together as
often as chance predicts), and $r^2$ the squared [correlation](../terms/correlation.md) between the two
allele indicators.

LD means significant variants come in correlated blocks. Clumping ($r^2 < 0.1$
within 250 kb) yields approximately independent signals; conditional analysis
and [fine-mapping](../terms/fine-mapping-and-credible-set.md) (computing [posterior](../terms/prior-and-posterior.md) inclusion probabilities and 95% credible
sets) identify likely causal variants. **The lead SNP is usually not the causal
variant.**

**Rare variants.** Single-variant tests have no power at [MAF](../terms/minor-allele-frequency.md) $< 0.1\%$, so
aggregate within a gene. Burden tests assume one direction of effect; SKAT is a
variance-component score test that does not:

$$Q = \sum_{j=1}^{J} w_j S_j^2, \qquad S_j = \mathbf{g}_j^\top(\mathbf{y}-\hat{\boldsymbol\mu}), \tag{24.7}$$

where $J$ is the number of rare variants in the gene, $\mathbf{g}_j$ the vector
of allele dosages of variant $j$ across individuals, $\hat{\boldsymbol\mu}$ the
fitted values of the null model (covariates only), $S_j$ the score of variant
$j$ (large when carriers have unusual phenotypes), $w_j$ a weight that usually
up-weights rarer variants, and $Q$ the SKAT statistic, which follows a mixture
of $\chi^2_1$s. Squaring $S_j$ is what lets effects of opposite sign add up
instead of cancelling. SKAT-O adaptively combines the two.

**[Polygenic scores](../terms/polygenic-score.md).**

$$\mathrm{PGS}_i = \sum_{j=1}^{m} \hat\beta_j g_{ij}. \tag{24.8}$$

where $\hat\beta_j$ is the [GWAS](../terms/gwas.md) effect estimate of variant $j$, $g_{ij}$ the
dosage of person $i$ at variant $j$, and $m$ the number of variants in the
score.

Three failure modes: (i) weights fitted and evaluated on overlapping samples
([leakage](../terms/data-leakage.md)); (ii) LD not accounted for (use LDpred/lassosum rather than raw
clumping when possible); (iii) **portability decay**: scores trained in
European-ancestry cohorts typically lose 50-80% of their predictive $R^2$ in
African-ancestry cohorts because LD patterns and allele frequencies differ.
Report the ancestry of both training and test data.

**Mendelian [randomisation](../terms/randomisation.md).** Using variants as instruments for exposure $X$ on
outcome $Y$, the inverse-variance-weighted estimate is

$$\hat\beta_{\mathrm{IVW}} = \frac{\sum_j \hat\beta_{Xj}\hat\beta_{Yj}/\sigma_{Yj}^2}
{\sum_j \hat\beta_{Xj}^2/\sigma_{Yj}^2}. \tag{24.9}$$

Valid only under three assumptions: relevance ($\beta_{Xj}\ne0$; check the
F-statistic $> 10$), independence (no confounding of instrument-outcome), and
**exclusion restriction** (no pathway from instrument to outcome except through
$X$). The third is untestable; MR-Egger's intercept and weighted-median
[estimators](../terms/estimator.md) are sensitivity analyses for horizontal pleiotropy, not proofs.

## Decision rules

1. Do QC first: call rates, MAF, HWE in controls, sex checks, relatedness,
   heterozygosity [outliers](../terms/outlier.md).
2. Control structure with PCs or an LMM; verify with $\lambda_{\mathrm{GC}}$ and
   a QQ plot.
3. Clump before counting "independent loci"; fine-map before naming a gene.
4. Never evaluate a PGS in samples that contributed to its weights, and report
   ancestry transferability.

## Why this topic matters

Learn association testing under population structure, relatedness, linkage disequilibrium, phenotype heterogeneity, and extreme multiplicity. Current Bioconductor tools support large GWAS data storage, quality control, frequentist analysis, and Bayesian variable-selection approaches.[^34][^35]

### What it covers

- Genotype calls, allele dosage, imputation probabilities, and variant annotation.
- Sample call rate, variant call rate, allele frequency, Hardy-Weinberg checks, and heterozygosity.
- Sex checks, duplicates, relatedness, and sample swaps.
- Population structure and ancestry principal components.
- Quantitative and binary trait association models.
- Additive, dominant, recessive, and [interaction](../terms/interaction.md) models.
- Linear and logistic mixed models for relatedness.
- Rare-variant burden and kernel tests.
- Linkage disequilibrium and clumping.
- Genome-wide thresholds and false-discovery control.
- Genomic inflation, QQ plots, and [calibration](../terms/calibration.md).
- Fine mapping, conditional analysis, [colocalization](../terms/colocalisation.md), and credible sets.
- Polygenic scores, [cross-validation](../terms/cross-validation.md), ancestry transferability, and [overfitting](../terms/overfitting.md).
- [Mendelian randomization](../terms/instrumental-variable-and-mendelian-randomisation.md) assumptions and pleiotropy.

### Data to practise on

- SNP dosage matrices with quantitative traits.
- Case-control genotype data.
- Family or biobank cohorts with related individuals.
- Summary statistics plus LD reference data.

### What you should be able to decide

- Determine whether population structure and relatedness require PCs, kinship models, or stratification.
- Separate association, fine-mapping probability, prediction, and causal claims.
- Avoid data leakage when tuning and testing polygenic scores.
- Assess whether a reference panel and study population are compatible.

## Real data to try

**1000 Genomes** ([internationalgenome.org](https://www.internationalgenome.org/))
for genotypes and genuine population structure; `snpStats` ships small example
data for mechanics.

Population structure is the whole lesson of module 24, and 1000 Genomes has
real structure rather than simulated structure - compute principal components
on the genotype matrix and watch them recover continental ancestry.

## Sources

[^gwas1]: Uffelmann E, et al. (2021). Genome-wide association studies. *Nature Reviews Methods Primers* 1:59.
[^34]: [GWAS.BAYES](https://bioconductor.org/packages/release/bioc/html/GWAS.BAYES.html) - This package is built to perform GWAS analysis using Bayesian techniques. Currently, GWAS.BAYES has ...
[^35]: [GWASTools: Tools for Genome Wide Association Studies](https://bioconductor.org/packages/release/bioc/manuals/GWASTools/man/GWASTools.pdf)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 58: Peaks: CUT&RUN, CUT&Tag and ChIP-seq](topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md) | Next: [Topic 53: An epigenome-wide association study, start to finish](topic-53-an-epigenome-wide-association-study-start-to-finish.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
