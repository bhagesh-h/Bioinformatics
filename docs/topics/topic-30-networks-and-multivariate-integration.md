# Topic 30: Networks and multivariate integration

**Notebook:** `30` [Python](../../statsPy/notebooks/bioinformatics/30_networks_and_multiomics.ipynb) | [R](../../statsR/notebooks/bioinformatics/30_networks_and_multiomics.Rmd), step 63 of 72 in the [reading order](../guide/reading-order.md).

## The question

Which coordinated programmes exist across features and assays, and would they
appear again in an independent cohort?

## Key equations

**Co-expression networks (WGCNA).** Soft-threshold the [correlation](../terms/correlation.md) to
approximate a scale-free topology:

$$a_{ij} = \big|\operatorname{cor}(x_i,x_j)\big|^{\beta}. \tag{30.1}$$

where $a_{ij}$ is the connection strength between genes $i$ and $j$, $x_i$
and $x_j$ their expression profiles, and $\beta$ the soft-thresholding power:
with $\beta = 6$, a correlation of 0.9 gives $a = 0.53$ and 0.5 gives
$a = 0.016$.

Choosing $\beta$ by scale-free fit avoids the arbitrariness of a hard cutoff and
emphasises strong correlations. The topological overlap measure adds shared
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
modules are unstable. WGCNA's own guidance is $n \ge 15$, preferably $\ge 20$.

**Graphical models.** Marginal correlation confuses direct and indirect
association. The graphical [lasso](../terms/lasso-and-ridge-regression.md) estimates a sparse precision matrix (10.6):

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
$\mathbf{S}$ is singular.

**Two-block integration.** Canonical correlation analysis finds paired directions
maximising cross-block correlation:

$$\max_{\mathbf{a},\mathbf{b}}\ \operatorname{cor}\big(\mathbf{X}\mathbf{a},\ \mathbf{Y}\mathbf{b}\big). \tag{30.5}$$

where $\mathbf{X}$ and $\mathbf{Y}$ are two assays measured on the same
samples, and $\mathbf{a}$, $\mathbf{b}$ weight vectors whose combinations
$\mathbf{X}\mathbf{a}$ and $\mathbf{Y}\mathbf{b}$ are as correlated as
possible.

Classical CCA requires $n > p_X + p_Y$ and is useless in omics; **sparse CCA**
adds $\ell_1$ penalties on $\mathbf{a},\mathbf{b}$. PLS instead maximises
*covariance*, which is more stable because it does not divide by nearly-singular
within-block covariance matrices.

**Multi-block latent factors (MOFA-style).** Decompose $M$ assays sharing samples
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

- **Preservation statistics** in an independent dataset (WGCNA's $Z_{\text{summary}}$).
- **[Permutation](../terms/permutation-test.md) null** for module-trait associations.
- **Stability** across subsamples and hyperparameters.
- **[Cross-validation](../terms/cross-validation.md) at the biological-unit level** if anything is predictive.

## Decision rules

1. Decide the goal - visualisation, latent biology, prediction, or mechanism -
   before picking a method; they have different validation standards.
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

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 29: Functional enrichment and pathway statistics](topic-29-functional-enrichment-and-pathway-statistics.md) | Next: [Topic 41: Trajectory inference and pseudotime](topic-41-trajectory-inference-and-pseudotime.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
