# Topic 52: Trees, forests, embeddings and NMF

**Notebook:** `52` [Python](../../statsPy/notebooks/core/52_trees_embeddings_and_nmf.ipynb) | [R](../../statsR/notebooks/core/52_trees_embeddings_and_nmf.Rmd), step 36 of 74 in the [reading order](../guide/reading-order.md).

## The question

Which prediction tools find [interactions](../terms/interaction.md) and thresholds without being told,
how should they be validated, what can and cannot be read from t-SNE and
UMAP pictures, and how do you split non-negative data into additive parts?

## Key equations

**Gini impurity** of a node with class shares $p_c$:

$$G = 1 - \sum_{c} p_c^2. \tag{52.1}$$

where $G = 0$ for a pure node. A tree chooses, at each node, the split with
the lowest size-weighted impurity of its two children (greedy, one split at
a time).

**Averaging correlated trees.** For $B$ trees, each with prediction [variance](../terms/variance.md)
$\sigma^2$ and pairwise [correlation](../terms/correlation.md) $\rho$,

$$\operatorname{Var}\Big(\frac{1}{B}\sum_{b=1}^{B} T_b\Big) = \rho\,\sigma^2 + \frac{1 - \rho}{B}\,\sigma^2. \tag{52.2}$$

where $T_b$ is tree $b$'s prediction. [Bootstrap](../terms/bootstrap.md) samples and random feature
subsets lower $\rho$; more trees shrink the second term ([random forest](../terms/random-forest.md)).

**Gradient boosting** (squared error):

$$F_m(x) = F_{m-1}(x) + \nu\, h_m(x), \qquad h_m = \arg\min_{h} \sum_i \big(y_i - F_{m-1}(x_i) - h(x_i)\big)^2. \tag{52.3}$$

where $h_m$ is a small tree fitted to the current [residuals](../terms/residual.md) and $\nu$ the
learning rate. The number of rounds is a tuning parameter chosen by
[cross-validation](../terms/cross-validation.md).

**NMF by multiplicative updates** for a non-negative matrix
$\mathbf V \approx \mathbf W\mathbf H$:

$$\mathbf H \leftarrow \mathbf H \odot \frac{\mathbf W^\top\mathbf V}{\mathbf W^\top\mathbf W\mathbf H}, \qquad \mathbf W \leftarrow \mathbf W \odot \frac{\mathbf V\mathbf H^\top}{\mathbf W\mathbf H\mathbf H^\top}. \tag{52.4}$$

where $\odot$ and the division act entry-wise and all entries stay
non-negative. Each update does not increase

$$\|\mathbf V - \mathbf W\mathbf H\|_F^2 = \sum_{i,j}\big(V_{ij} - (\mathbf W\mathbf H)_{ij}\big)^2. \tag{52.5}$$

where $\|\cdot\|_F$ is the Frobenius norm. Rows of $\mathbf H$ are parts
(signatures, cell-type profiles) and $\mathbf W$ their amounts; unlike [PCA](../terms/principal-component-analysis.md)
(Topic 17) the parts are additive. The rank is chosen in advance and the
solution is unique only up to order and scaling.

**[Embeddings](../terms/embedding.md).** t-SNE matches neighbour probabilities (set by the
perplexity) between the data and a 2-D map; UMAP builds a nearest-neighbour
graph (set by the number of neighbours) and lays it out. Both preserve local
neighbourhoods; cluster sizes, distances between clusters and axes are not
interpretable, and results change with the settings and the seed.

## Decision rules

1. Tune tree depth, forest size or boosting rounds by cross-validation, with
   all selection inside the folds (Topic 31).
2. Treat importance scores as model descriptions, not causal or biological
   rankings; correlated features share importance.
3. Use t-SNE and UMAP for looking; quantify on the original data.
4. Use NMF for additive non-negative mixtures (signatures, [deconvolution](../terms/deconvolution.md));
   check the stability of the parts across ranks and starts.

## Why this topic matters

**The decision it supports:** Validated ensembles; honest use of t-SNE/UMAP; NMF parts.

**What goes wrong without it:** Reading distances off UMAP plots.

## Sources

- Alexandrov LB, et al. (2013). Signatures of mutational processes in human cancer. *Nature* 500:415-421. [doi](https://doi.org/10.1038/nature12477)
- Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
- Friedman JH (2001). Greedy function approximation: a gradient boosting machine. *Annals of Statistics* 29(5):1189-1232. [doi](https://doi.org/10.1214/aos/1013203451)
- Kobak D, Berens P (2019). The art of using t-SNE for single-cell transcriptomics. *Nature Communications* 10:5416. [doi](https://doi.org/10.1038/s41467-019-13056-x)
- Lee DD, Seung HS (1999). Learning the parts of objects by non-negative matrix factorization. *Nature* 401:788-791. [doi](https://doi.org/10.1038/44565)
- Strobl C, Boulesteix AL, Zeileis A, Hothorn T (2007). Bias in random forest variable importance measures: illustrations, sources and a solution. *BMC Bioinformatics* 8:25. [doi](https://doi.org/10.1186/1471-2105-8-25)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 31: Statistical learning and biomarker prediction](topic-31-statistical-learning-and-biomarker-prediction.md) | Next: [Topic 32: Causal inference for observational bioinformatics](topic-32-causal-inference-for-observational-bioinformatics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
