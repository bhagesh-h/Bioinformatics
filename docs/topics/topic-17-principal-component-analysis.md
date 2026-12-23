# Topic 17: Principal component analysis

**Notebook:** `17` [Python](../../statsPy/notebooks/core/17_pca.ipynb) | [R](../../statsR/notebooks/core/17_pca.Rmd), step 29 of 74 in the [reading order](../guide/reading-order.md).

## The question

What are the dominant axes of variation, and is the largest one biology or
technology? [PCA](../terms/principal-component-analysis.md) answers the first; only metadata answers the second.[^pca1][^pca2]

## Key equations

**Definition.** PCA finds orthonormal directions maximising projected [variance](../terms/variance.md):

$$\mathbf{v}_1 = \arg\max_{\|\mathbf{v}\|=1} \operatorname{Var}(\tilde{\mathbf{X}}\mathbf{v})
= \arg\max_{\|\mathbf{v}\|=1} \mathbf{v}^\top\mathbf{S}\mathbf{v}. \tag{17.1}$$

where $\tilde{\mathbf{X}}$ is the centred data matrix ($n$ samples by $p$
features, each column shifted to mean 0), $\mathbf{v}$ a direction in feature
space of unit length, $\tilde{\mathbf{X}}\mathbf{v}$ the coordinates of all
samples along that direction, and
$\mathbf{S} = \tilde{\mathbf{X}}^\top\tilde{\mathbf{X}}/(n-1)$ the sample [covariance](../terms/covariance.md)
matrix.

The Lagrangian $\mathbf{v}^\top\mathbf{S}\mathbf{v} - \lambda(\mathbf{v}^\top\mathbf{v}-1)$
differentiates to $\mathbf{S}\mathbf{v} = \lambda\mathbf{v}$: **the solution is
the leading eigenvector**, and the maximised variance is the [eigenvalue](../terms/eigenvalue-and-singular-value.md). That
two-line derivation is all PCA is.

**Via SVD.** With $\tilde{\mathbf{X}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$
($n$ samples x $p$ features, centred):

$$\underbrace{\mathbf{Z} = \tilde{\mathbf{X}}\mathbf{V} = \mathbf{U}\mathbf{D}}_{\text{scores } (n\times k)},
\qquad \underbrace{\mathbf{V}}_{\text{loadings } (p\times k)}, \qquad
\lambda_j = \frac{d_j^2}{n-1}. \tag{17.2}$$

$$\mathrm{PVE}_j = \frac{d_j^2}{\sum_{m} d_m^2} = \frac{\lambda_j}{\sum_m \lambda_m}. \tag{17.3}$$

where $d_j$ is the $j$-th singular value, $\lambda_j$ (lambda) the variance
along PC $j$, $m$ runs over all PCs, and $\mathrm{PVE}_j$ the proportion of
variance explained by PC $j$.

![Principal component analysis](../figures/glossary/pca.png)

*Left: PC1 is the direction of greatest spread in two correlated genes. Right: 60 samples x 500 genes projected onto the first two PCs.*

**Scores** are sample coordinates (plot these to see sample structure);
**loadings** are feature weights (read these to interpret what a PC means). The
reconstruction is $\tilde{\mathbf{X}} \approx \mathbf{Z}_k\mathbf{V}_k^\top$.

**Centering is mandatory; scaling is a decision.** Without centering, PC1 just
points at the mean vector. Scaling to unit variance means

$$\text{correlation PCA} \iff \text{covariance PCA on standardised features}. \tag{17.4}$$

where "correlation PCA" means PCA of the correlation matrix; it equals PCA of the
covariance matrix after each feature is scaled to mean 0 and SD 1.

Choose:
- **Scale** when features have different units or wildly different variances for
  technical reasons (raw clinical biomarkers: mg/dL vs cells/µL).
- **Do not scale** when features share units and the variance differences are the
  biology you want (log-expression, [M-values](../terms/beta-value-and-m-value.md), arcsinh cytometry). Scaling
  log-expression up-weights the noisiest low-expressed genes.

**How many components?** Three defensible answers:

*Broken stick / parallel analysis (Horn's):* keep $\lambda_j$ exceeding the
$95$th percentile of eigenvalues from permuted data (each feature permuted
independently to destroy [correlation](../terms/correlation.md) while preserving marginals).[^buja]
Patterson et al. (2006) built a formal test of the same question for genetic
data.[^patterson]

*Random-matrix threshold (Marchenko-Pastur):* for pure noise with $p/n \to \gamma$,
eigenvalues of the sample correlation matrix are bounded above by

$$\lambda_{+} = \big(1+\sqrt{\gamma}\big)^2. \tag{17.5}$$

![Parallel analysis](../figures/topics/t17_parallel_analysis.png)

*Variance explained by each PC in real data (blue) against data with each gene shuffled independently (grey): only PCs above the grey curve carry structure.*

Components above $\lambda_+$ carry signal. With $p = 2000$, $n = 50$,
$\gamma = 40$, so $\lambda_+ = (1+6.32)^2 \approx 53.6$ - a sobering reminder of
how large noise eigenvalues get when $p \gg n$.

*Scree elbow:* useful, informal, and seed-independent - but do not over-read it.

**Sign and rotation indeterminacy.** If $(\mathbf{u}_j, \mathbf{v}_j)$ is a
solution so is $(-\mathbf{u}_j, -\mathbf{v}_j)$; PC signs are arbitrary and vary
between software versions. Never interpret the sign of a PC as direction of
biology without anchoring it to a known feature. Moreover, if
$\lambda_j \approx \lambda_{j+1}$, the individual eigenvectors are unstable
(only the subspace they span is well defined) - a genuine reproducibility trap.

**PCA is not batch correction and not a test.** Two specific errors:

1. *Overinterpreting separation.* With few samples and many features, groups can
   seem to separate in the top PCs by chance. Permute the group labels and recompute the
   between-group separation in PC space to get a null distribution.
2. *Circularity / double dipping.* Selecting features by a PC and then testing
   those features against the same PC or the same grouping guarantees
   significance. If you must do both, split the data or use selective-inference
   corrections.

**Associating PCs with metadata** is the most valuable PCA output in
bioinformatics. For each PC $j$ and each metadata variable $w$, regress
$\mathbf{z}_j$ on $w$ and record $R^2$ and a [p-value](../terms/p-value.md):

$$R^2_{j,w} = \operatorname{cor}^2(\mathbf{z}_j, w) \quad\text{(continuous } w). \tag{17.6}$$

Tabulate PC x [covariate](../terms/covariate.md) $R^2$. If PC1 is 60% explained by processing date, you
have a batch problem (Topic 19), not a discovery.

**Robust, sparse, and probabilistic variants.**
- *Sparse PCA* adds an $\ell_1$ penalty on loadings for interpretability.
- *Probabilistic PCA* models $\mathbf{x} = \mathbf{W}\mathbf{z} + \boldsymbol\mu + \boldsymbol\epsilon$
  with $\boldsymbol\epsilon\sim\mathcal{N}(0,\sigma^2\mathbf{I})$, which handles
  missing values properly via EM instead of requiring imputation first.
- *GLM-PCA* replaces the [Gaussian](../terms/normal-distribution.md) reconstruction loss with a count [likelihood](../terms/likelihood-and-maximum-likelihood.md) -
  the principled choice for raw [UMI](../terms/umi.md) counts, avoiding the log(x+1) distortion.

## Decision rules

1. Always centre. Scale only with a stated reason.
2. Interpret PCs through loadings and metadata associations (17.6), never
   through the appearance of a [scatter plot](../terms/scatter-plot.md).
3. Report the PVE for every displayed component, and use equal aspect ratio so
   distances are not visually distorted.
4. Keep PCA used for QC separate from PCs used as model covariates, and never
   test features on the same data that defined the component.

## Why this topic matters

Learn PCA as unsupervised variance decomposition, not a classifier or formal batch-correction method. PCA creates orthogonal linear combinations that summarize variation in high-dimensional measurements, but the largest variation need not be the biology of interest.[^16][^17]

### What it covers

- PCA through covariance eigen-decomposition and singular value decomposition.
- Scores, loadings, eigenvalues, and proportion of variance explained.
- Centering, unit-variance scaling, and feature weighting.
- Covariance PCA versus correlation PCA.
- Scree plots, biplots, loading plots, and contribution measures.
- Sign indeterminacy and rotational interpretation.
- Sample PCA versus feature PCA.
- PCA after variance-stabilizing or log transformations.
- Association of PCs with batch, condition, [library size](../terms/library-size.md), sex, and other covariates.
- [Outlier](../terms/outlier.md) and influence assessment.
- Selecting components for visualization versus downstream modelling.
- Sparse, robust, probabilistic, and supervised alternatives.
- Why testing features selected from the same PCA can create circularity.

### Data to practise on

- Variance-stabilized bulk RNA-seq expression.
- [Log-transformed](../terms/log-transform.md) proteomics or metabolomics intensities.
- M-values from methylation arrays.
- Arcsinh-transformed cytometry summaries.
- Standardized continuous clinical biomarkers.

### What you should be able to decide

- Decide whether to scale features based on units and variance structure.
- Interpret a PC through loadings and metadata associations, not through plot appearance alone.
- Avoid presenting separation as proof of a biological effect.
- Distinguish PCA used for quality control from PCs used as covariates.

## Sources

[^pca1]: Lever J, Krzywinski M, Altman N (2017). Principal component analysis. *Nature Methods* 14:641-642.
[^pca2]: Ma S, Dai Y (2011). Principal component analysis based methods in bioinformatics studies. *Briefings in Bioinformatics* 12(6):714-722.
[^16]: [Principal component analysis based methods in bioinformatics studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC3220871/) - ...bioinformatics data, a unique challenge arises from the high dimensionality of measurements. With...
[^17]: [Principal component analysis | Nature Methods](https://www.nature.com/articles/nmeth.4346) - PCA helps you interpret your data, but it will not always find the important patterns.
[^buja]: Buja A, Eyuboglu N (1992). Remarks on parallel analysis. *Multivariate Behavioral Research* 27(4):509-540. [doi](https://doi.org/10.1207/s15327906mbr2704_2)
[^patterson]: Patterson N, Price AL, Reich D (2006). Population structure and eigenanalysis. *PLoS Genetics* 2(12):e190. [doi](https://doi.org/10.1371/journal.pgen.0020190)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 16: Matrix algebra for high-dimensional biology](topic-16-matrix-algebra-for-high-dimensional-biology.md) | Next: [Topic 18: Distances, clustering, and embeddings](topic-18-distances-clustering-and-embeddings.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
