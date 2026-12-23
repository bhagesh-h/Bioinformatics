# Topic 53: An epigenome-wide association study, start to finish

**Notebook:** `53` [Python](../../statsPy/notebooks/bioinformatics/53_ewas_start_to_finish.ipynb) | [R](../../statsR/notebooks/bioinformatics/53_ewas_start_to_finish.Rmd), step 54 of 74 in the [reading order](../guide/reading-order.md).

## The question

How do you run an epigenome-wide association study ([EWAS](../terms/ewas.md)) from one model per
[CpG](../terms/cpg.md) to replication, [meta-analysis](../terms/meta-analysis.md) and [enrichment](../terms/gene-set-and-enrichment.md), and where does each step
go wrong?

## Key equations

**One model per CpG**, the same design for all $J$ CpGs:

$$M_{ij} = \beta_{0j} + \beta_{1j}\,x_i + \boldsymbol\gamma_j^\top \mathbf c_i + \varepsilon_{ij}, \qquad \hat{\mathbf B} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf M^\top. \tag{53.1}$$

where $M_{ij}$ is the [M-value](../terms/beta-value-and-m-value.md) of CpG $j$ in person $i$, $x_i$ the exposure,
$\mathbf c_i$ the [covariates](../terms/covariate.md) (age, sex, batch, cell-type proportions), and
$\hat{\mathbf B}$ holds all CpGs' coefficients in its columns. Cell mix is a
common [confounder](../terms/confounder.md) when the exposure changes blood composition.

**Genomic inflation.**

$$\lambda = \frac{\operatorname{median}(z_j^2)}{\chi^2_{1,\,0.5}} = \frac{\operatorname{median}(z_j^2)}{0.455}. \tag{53.2}$$

where $z_j$ is the [test statistic](../terms/test-statistic.md) of CpG $j$. $\lambda > 1$ arises from [bias](../terms/bias.md)
(confounding, batch) and also from many true small effects, which are common
in EWAS; dividing $z_j^2$ by $\lambda$ removes both.

**Empirical null.**

$$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}, \qquad \hat\mu_0 = \operatorname{median}(z), \quad \hat\sigma_0 = \frac{\mathrm{IQR}(z)}{1.349}. \tag{53.3}$$

where $\hat\mu_0$ and $\hat\sigma_0$ estimate the null distribution from the
centre of the z-values (Efron; `bacon` fits a mixture). No correction can
distinguish widespread true signal from bias; design must remove bias.

**Fixed-effect meta-analysis across cohorts** $k = 1, \dots, K$:

$$\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \quad w_k = \frac{1}{\mathrm{SE}_k^2}, \quad \mathrm{SE}_{\text{meta}} = \Big(\sum_k w_k\Big)^{-1/2}, \quad Q = \sum_k w_k(\hat\beta_k - \hat\beta_{\text{meta}})^2 \sim \chi^2_{K-1}. \tag{53.4}$$

where $Q$ is Cochran's heterogeneity statistic (Topic 38). Replication is
judged by [FDR](../terms/false-discovery-rate.md) in the replication set plus direction agreement, tested with
the [sign test](../terms/sign-test.md) (eq. (47.2)).

**Matched-background enrichment.**

$$p = \frac{1 + \#\{b : E_b \ge E_{\text{obs}}\}}{1 + B}. \tag{53.5}$$

where $E_{\text{obs}}$ counts hits in an annotation and $E_b$ the same count
for random CpG set $b$ drawn to match the hits on properties that affect
detection (mean methylation, probe density, CpG content), $B$ sets in all.
Region-based tools (GREAT) instead weight by the genomic span of each gene's
regulatory domain.

**Detecting a clone from reads.** A clone with [variant allele fraction](../terms/variant-allele-fraction.md)
$f$ at depth $d$ gives $A \sim \text{Binomial}(d, f)$ mutant reads, and a caller
that needs $a$ of them finds it with probability

$$P(\text{called} \mid f, d) = 1 - \sum_{k=0}^{a-1} \binom{d}{k} f^k (1-f)^{d-k}. \tag{53.6}$$

where $f$ is the share of reads carrying the mutation, $d$ the number of
reads covering the site and $a$ the smallest number of mutant reads the
caller accepts. At 40x, clones below about 10% are often missed.

**Carriers counted as controls.** If a share $m$ of the people called
controls are carriers ([misclassification](../terms/misclassification.md)),

$$\hat\Delta = (\mu_{\text{called}} - \mu_0) - m\,(\mu_{\text{missed}} - \mu_0). \tag{53.7}$$

where $\mu_{\text{called}}$, $\mu_{\text{missed}}$ and $\mu_0$ are the mean
outcome of called carriers, missed carriers and true non-carriers. The last
term pulls the estimate toward zero. Because a clone changes methylation
only in its own cells, larger clones show larger shifts, so a stricter
definition (VAF above 10%) is expected to give a larger estimate.

**Genomic control for one cohort before pooling.**

$$z_{\text{GC}} = \frac{z}{\sqrt{\lambda}}, \qquad \mathrm{SE}_{\text{GC}} = \mathrm{SE}\,\sqrt{\lambda}. \tag{53.8}$$

where $\lambda$ is that cohort's inflation (eq. (53.2)). It divides each
$z^2$ by $\lambda$ and lowers the cohort's weight by the same factor; it
removes real signal as well as bias, so it is kept for high values such as
$\lambda > 1.5$.

**Cohorts that share people** ([sample overlap](../terms/sample-overlap.md)). Two estimates with
[correlation](../terms/correlation.md) $\rho$ pool as

$$\operatorname{Var}(\hat\beta_{\text{meta}}) = \frac{w_1^2 v_1 + w_2^2 v_2 + 2\,w_1 w_2\,\rho\,\sqrt{v_1 v_2}}{(w_1 + w_2)^2}, \qquad \rho \approx \frac{n_s}{\sqrt{n_1 n_2}}. \tag{53.9}$$

where $v_k = \mathrm{SE}_k^2$, $w_k = 1/v_k$, $n_s$ is the number of shared
people and $n_1, n_2$ the cohort sizes. $\rho$ can also be estimated as the
correlation of the two cohorts' z-values over null CpGs. Eq. (53.4) is the
case $\rho = 0$.

**Comparing two EWAS, and eQTM on [residuals](../terms/residual.md).** The similarity of two
signatures (CHIP and age, say) is the correlation of their z-values over
CpGs; a confounder shared by the two exposures, or shared people, creates a
correlation on its own. An [eQTM](../terms/eqtm-and-mqtl.md) regresses a gene's expression on a CpG's
methylation with covariates. By the [Frisch-Waugh-Lovell theorem](../terms/frisch-waugh-lovell-theorem.md), removing the
covariates from both first gives the same slope:

$$\hat b = \frac{\tilde{\mathbf m}^\top \tilde{\mathbf e}}{\tilde{\mathbf m}^\top \tilde{\mathbf m}}, \qquad \tilde{\mathbf m} = (\mathbf I - \mathbf H_C)\,\mathbf m, \quad \tilde{\mathbf e} = (\mathbf I - \mathbf H_C)\,\mathbf e. \tag{53.10}$$

where $\mathbf m$ is the CpG's methylation across people, $\mathbf e$ the
gene's expression and $\mathbf H_C = \mathbf C(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$
the matrix that fits the covariates $\mathbf C$. The residual regression's
[standard error](../terms/standard-error.md) needs $n - p - 1$ [degrees of freedom](../terms/degrees-of-freedom.md), not $n - 2$.

## Decision rules

1. Adjust for age, sex, batch and estimated cell proportions; check whether
   the exposure changes cell mix.
2. Treat $\lambda > 1$ as a warning, not a correction factor; report results
   with and without any correction.
3. Replicate by FDR and sign (a cohort with few carriers may simply lack
   [power](../terms/power.md)), then meta-analyse and inspect heterogeneity.
4. Test enrichment against a matched background, never against all probes
   when detection depends on probe properties.
5. Report how carriers were called (depth, VAF threshold), expect missed
   small clones among controls, and repeat with a stricter definition.
6. Before a meta-analysis, check each cohort's $\lambda$ and whether cohorts
   share people; use eq. (53.9) when they do.
7. Before reading two correlated EWAS signatures as shared biology, check
   that each model adjusts for what links the two exposures, and say which
   CpGs the correlation was computed on.

## Why this topic matters

**The decision it supports:** Per-CpG models, inflation, replication, matched enrichment, clone calling, pooling cohorts.

**What goes wrong without it:** Genomic control removing real signal; naive backgrounds.

## Sources

- Breeze CE, et al. (2016). eFORGE: a tool for identifying cell type-specific signal in epigenomic data. *Cell Reports* 17(8):2137-2150. [doi](https://doi.org/10.1016/j.celrep.2016.10.059)
- Devlin B, Roeder K (1999). Genomic control for association studies. *Biometrics* 55(4):997-1004. [doi](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
- Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
- Jaiswal S, et al. (2014). Age-related clonal hematopoiesis associated with adverse outcomes. *New England Journal of Medicine* 371(26):2488-2498. [doi](https://doi.org/10.1056/NEJMoa1408617)
- Kirmani S, et al. (2025). Epigenome-wide DNA methylation association study of CHIP provides insight into perturbed gene regulation. *Nature Communications* 16:4678. [doi](https://doi.org/10.1038/s41467-025-59333-w)
- Lin DY, Sullivan PF (2009). Meta-analysis of genome-wide association studies with overlapping subjects. *American Journal of Human Genetics* 85(6):862-872. [doi](https://doi.org/10.1016/j.ajhg.2009.11.001)
- McLean CY, et al. (2010). GREAT improves functional interpretation of cis-regulatory regions. *Nature Biotechnology* 28(5):495-501. [doi](https://doi.org/10.1038/nbt.1630)
- Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)
- Uddin MDM, et al. (2022). Clonal hematopoiesis of indeterminate potential, DNA methylation, and risk for coronary artery disease. *Nature Communications* 13:5350. [doi](https://doi.org/10.1038/s41467-022-33093-3)
- van Iterson M, van Zwet EW, Heijmans BT (2017). Controlling bias and inflation in epigenome- and transcriptome-wide association studies using the empirical null distribution. *Genome Biology* 18:19. [doi](https://doi.org/10.1186/s13059-016-1131-9)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 24: Genotypes, GWAS, and statistical genetics](topic-24-genotypes-gwas-and-statistical-genetics.md) | Next: [Topic 54: Aging clocks and mortality scores](topic-54-aging-clocks-and-mortality-scores.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
