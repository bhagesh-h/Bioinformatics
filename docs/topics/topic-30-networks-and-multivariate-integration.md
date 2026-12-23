# Topic 30: Networks and multivariate integration

**Notebook:** `30` [Python](../../statsPy/notebooks/bioinformatics/30_networks_and_multiomics.ipynb) | [R](../../statsR/notebooks/bioinformatics/30_networks_and_multiomics.Rmd), step 65 of 74 in the [reading order](../guide/reading-order.md).

## The question

Which coordinated programmes exist across features and assays, and would they
appear again in an independent cohort?

## Key equations

**Co-expression networks (WGCNA[^wgcna]).** Soft-threshold the [correlation](../terms/correlation.md) to
approximate a scale-free topology:[^soft]

$$a_{ij} = \big|\operatorname{cor}(x_i,x_j)\big|^{\beta}. \tag{30.1}$$

where $a_{ij}$ is the connection strength between genes $i$ and $j$, $x_i$
and $x_j$ their expression profiles, and $\beta$ the soft-thresholding power:
with $\beta = 6$, a correlation of 0.9 gives $a = 0.53$ and 0.5 gives
$a = 0.016$.

A soft threshold avoids the arbitrariness of a hard cutoff and
emphasises strong correlations. The scale-free rule is a convention: in nearly 1000 real networks
a strong form of this structure was rare,[^scalefree] so try another power too. The topological overlap measure adds shared
neighbourhood information, which is more robust to noise than pairwise
correlation:

$$\mathrm{TOM}_{ij} = \frac{\sum_{u\ne i,j} a_{iu}a_{uj} + a_{ij}}
{\min(k_i,k_j) + 1 - a_{ij}}, \qquad k_i = \sum_u a_{iu}. \tag{30.2}$$

where $a_{ij}$ is the connection strength between genes $i$ and $j$,
$x_i$ the expression profile of gene $i$ across samples, $\beta$ the
soft-thresholding power (commonly 6-12), $k_i$ the *connectivity* of gene $i$,
$u$ runs over all other genes, and $\mathrm{TOM}_{ij}$ the topological overlap,
high when $i$ and $j$ share many strong neighbours.

![Soft thresholding and partial correlation](../figures/topics/t30_networks.png)

*Left: raising $|r|$ to a [power](../terms/power.md) keeps strong correlations and suppresses weak ones. Right: in a chain A -> B -> C, A and C are correlated, but their [partial correlation](../terms/precision-matrix-and-partial-correlation.md) given B is near zero.*

Modules come from hierarchical [clustering](../terms/clustering.md) on $1-\mathrm{TOM}$; the **module
eigengene** is the first PC of the module's expression:

$$\mathbf{e}_M = \text{PC1 of } \mathbf{X}_M. \tag{30.3}$$

where $\mathbf{X}_M$ is the expression matrix of the genes in module $M$ and
$\mathbf{e}_M$ its first principal component score across samples.

Module-trait association then regresses $\mathbf{e}_M$ on the phenotype. Note the
sample-size trap: correlations estimated from $n < 20$ samples are so noisy that
modules are unstable. For RNA-seq, more than 20 samples were the minimum in a study of 1970
samples.[^ballouz]

**A module is not a pathway.** In bulk tissue, a changing mixture of cell types makes genes move
together. In brain and blood this explains much of the co-expression.[^cells] Batches do the same.
Removing the first principal components before building the network reduced false
links,[^parsana] but can also remove real biology.

**Graphical models.** Marginal correlation confuses direct and indirect
association. The graphical [lasso](../terms/lasso-and-ridge-regression.md)[^glasso] estimates a sparse precision matrix (10.6):

$$\hat{\boldsymbol\Theta} = \arg\max_{\boldsymbol\Theta \succ 0}
\Big\{\log\det\boldsymbol\Theta - \operatorname{tr}(\mathbf{S}\boldsymbol\Theta)
- \lambda\|\boldsymbol\Theta\|_1\Big\}. \tag{30.4}$$

where $\boldsymbol\Theta$ is the *precision matrix* (the inverse of the
[covariance](../terms/covariance.md) matrix), $\mathbf{S}$ the sample covariance, $\succ 0$ "positive
definite" (a valid precision matrix), $\log\det$ and $\operatorname{tr}$ the
log-determinant and trace (sum of diagonal entries), $\|\boldsymbol\Theta\|_1$
the sum of absolute entries, and $\lambda$ (lambda) the penalty strength:
larger $\lambda$, more entries set exactly to 0, fewer edges.

An edge is absent iff $\Theta_{ij}=0$, meaning conditional [independence](../terms/independence-of-observations.md) given all
other features. The $\ell_1$ penalty makes (30.4) solvable when $p > n$, where
$\mathbf{S}$ is singular. Links that are not explained by the measured genes may still come from
unmeasured ones. In a test of over 30 network methods none was best everywhere.[^marbach]

**Two-block integration.** Canonical correlation analysis finds paired directions
maximising cross-block correlation:

$$\max_{\mathbf{a},\mathbf{b}}\ \operatorname{cor}\big(\mathbf{X}\mathbf{a},\ \mathbf{Y}\mathbf{b}\big). \tag{30.5}$$

where $\mathbf{X}$ and $\mathbf{Y}$ are two assays measured on the same
samples, and $\mathbf{a}$, $\mathbf{b}$ weight vectors whose combinations
$\mathbf{X}\mathbf{a}$ and $\mathbf{Y}\mathbf{b}$ are as correlated as
possible.

Classical CCA needs many more samples than features. With few samples it reports high
correlations that vanish in new samples; in brain and behaviour data about 1000 people were not
enough.[^helmer] **Sparse CCA**[^pmd] adds $\ell_1$ penalties on $\mathbf{a},\mathbf{b}$. PLS instead maximises
*covariance*, which is more stable because it does not divide by nearly-singular
within-block covariance matrices.

**Multi-block latent factors (MOFA[^mofa]).** Decompose $M$ assays sharing samples
into common factors plus assay-specific loadings:

$$\mathbf{Y}^{(m)} = \mathbf{Z}\mathbf{W}^{(m)\top} + \mathbf{E}^{(m)}, \qquad m = 1,\dots,M. \tag{30.6}$$

where $M$ is the number of assays, $m$ indexes them, $\mathbf{Y}^{(m)}$ the
data of assay $m$ (samples by features), $\mathbf{Z}$ the factor values of each
sample, shared by all assays, $\mathbf{W}^{(m)}$ the loadings of assay $m$ (how
each feature responds to each factor), and $\mathbf{E}^{(m)}$ noise.

The interpretable output is the **[variance](../terms/variance.md) explained by each factor in each
assay**: a factor loading on all assays is shared biology (or a shared technical
artefact); a factor confined to one assay is assay-specific. Always check factors
against technical metadata before calling them biology - assays processed in the
same batches share technical factors, which (30.6) will happily merge into a
"shared" component.

**Validation is the whole game.** Modules and factors are unsupervised summaries
and will always be produced. Minimum standards:

- **Preservation statistics** in an independent dataset (WGCNA's $Z_{\text{summary}}$[^preserve]).
- **[Permutation](../terms/permutation-test.md) null** for module-trait associations.
- **Stability** across subsamples and hyperparameters.
- **[Cross-validation](../terms/cross-validation.md) at the biological-unit level** if anything is predictive.

## Decision rules

1. Decide the goal - visualisation, latent biology, prediction, or mechanism -
   before picking a method; they have different validation standards. In a comparison of nine
   multi-omics methods the best one depended on the goal.[^cantini]
2. Use partial correlation / graphical models for "direct" association claims.
3. Check that shared factors are not shared batches.
4. Report module preservation or factor reproducibility in independent data.

## Why this topic matters

Learn how co-expression, graphical models, latent factors, and multi-omics integration summarize coordinated biology while creating substantial tuning, stability, and validation challenges.

### What it covers

- Co-expression networks and adjacency construction.
- Modules, eigengenes, hubs, and module-trait association.
- Partial correlation and graphical models.
- Regularized covariance and precision matrices.
- Canonical correlation and partial [least squares](../terms/least-squares.md).
- Matrix factorization and latent-factor models.
- Joint versus data-block-specific variation.
- Supervised versus unsupervised integration.
- Sample matching and incomplete assay blocks.
- Batch and modality effects.
- Feature-selection stability.
- Permutation testing and external validation.

### Data to practise on

- Matched transcriptomics and proteomics.
- Methylation, expression, and phenotype measurements.
- Multi-tissue data from the same donors.
- MultiAssayExperiment-style cohorts with incomplete overlap.

### What you should be able to decide

- Decide whether the aim is visualization, latent biology, prediction, or mechanistic inference.
- Keep cross-validation at the biological-unit level.
- Distinguish shared technical factors from shared biology.
- Validate modules or latent factors in independent data.

## Real data to try

**TCGA multi-assay** via `curatedTCGAData`, which returns a
`MultiAssayExperiment` - the structure module 30 simulates. The **CLL
dataset** from the MOFA paper (Argelaguet *et al.* 2018, *Molecular Systems
Biology*) is the canonical multi-omics factor-analysis example.

## Sources

[^wgcna]: Langfelder P, Horvath S (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics* 9:559. [doi](https://doi.org/10.1186/1471-2105-9-559)
[^soft]: Zhang B, Horvath S (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology* 4:17. [doi](https://doi.org/10.2202/1544-6115.1128)
[^scalefree]: Broido AD, Clauset A (2019). Scale-free networks are rare. *Nature Communications* 10:1017. [doi](https://doi.org/10.1038/s41467-019-08746-5)
[^ballouz]: Ballouz S, Verleyen W, Gillis J (2015). Guidance for RNA-seq co-expression network construction and analysis: safety in numbers. *Bioinformatics* 31(13):2123-2130. [doi](https://doi.org/10.1093/bioinformatics/btv118)
[^cells]: Farahbod M, Pavlidis P (2020). Untangling the effects of cellular composition on coexpression analysis. *Genome Research* 30(6):849-859. [doi](https://doi.org/10.1101/gr.256735.119)
[^parsana]: Parsana P, et al. (2019). Addressing confounding artifacts in reconstruction of gene co-expression networks. *Genome Biology* 20:94. [doi](https://doi.org/10.1186/s13059-019-1700-9)
[^glasso]: Friedman J, Hastie T, Tibshirani R (2008). Sparse inverse covariance estimation with the graphical lasso. *Biostatistics* 9(3):432-441. [doi](https://doi.org/10.1093/biostatistics/kxm045)
[^marbach]: Marbach D, et al. (2012). Wisdom of crowds for robust gene network inference. *Nature Methods* 9(8):796-804. [doi](https://doi.org/10.1038/nmeth.2016)
[^helmer]: Helmer M, et al. (2024). On the stability of canonical correlation analysis and partial least squares with application to brain-behavior associations. *Communications Biology* 7:217. [doi](https://doi.org/10.1038/s42003-024-05869-4)
[^pmd]: Witten DM, Tibshirani R, Hastie T (2009). A penalized matrix decomposition, with applications to sparse principal components and canonical correlation analysis. *Biostatistics* 10(3):515-534. [doi](https://doi.org/10.1093/biostatistics/kxp008)
[^mofa]: Argelaguet R, et al. (2018). Multi-Omics Factor Analysis - a framework for unsupervised integration of multi-omics data sets. *Molecular Systems Biology* 14(6):e8124. [doi](https://doi.org/10.15252/msb.20178124)
[^preserve]: Langfelder P, Luo R, Oldham MC, Horvath S (2011). Is my network module preserved and reproducible? *PLoS Computational Biology* 7(1):e1001057. [doi](https://doi.org/10.1371/journal.pcbi.1001057)
[^cantini]: Cantini L, et al. (2021). Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. *Nature Communications* 12:124. [doi](https://doi.org/10.1038/s41467-020-20430-7)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 29: Functional enrichment and pathway statistics](topic-29-functional-enrichment-and-pathway-statistics.md) | Next: [Topic 41: Trajectory inference and pseudotime](topic-41-trajectory-inference-and-pseudotime.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
