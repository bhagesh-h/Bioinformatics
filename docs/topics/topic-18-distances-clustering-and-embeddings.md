# Topic 18: Distances, clustering, and embeddings

**Notebook:** `18` [Python](../../statsPy/notebooks/core/18_distances_and_clustering.ipynb) | [R](../../statsR/notebooks/core/18_distances_and_clustering.Rmd), step 30 of 74 in the [reading order](../guide/reading-order.md).

## The question

[Clustering](../terms/clustering.md) always returns clusters. Which of them would survive a different
distance, a different seed, or a different half of the data?

## Key equations

**Distances, and when each is right.**

$$d_{\text{Euclid}}(\mathbf{x},\mathbf{y}) = \sqrt{\sum_k (x_k-y_k)^2}, \qquad
d_{\text{Manh}} = \sum_k |x_k - y_k|. \tag{18.1}$$

$$d_{\text{corr}}(\mathbf{x},\mathbf{y}) = 1 - r_{\mathbf{x}\mathbf{y}}, \qquad
d_{\cos} = 1 - \frac{\mathbf{x}^\top\mathbf{y}}{\|\mathbf{x}\|\|\mathbf{y}\|}. \tag{18.2}$$

where $\mathbf{x}, \mathbf{y}$ are two profiles with entries $x_k, y_k$,
$r_{\mathbf{x}\mathbf{y}}$ their Pearson [correlation](../terms/correlation.md) (10.2), and
$\|\cdot\|$ the vector length (16.1).

Correlation distance ignores magnitude - right for grouping genes by *shape* of
expression profile, wrong for samples whose overall level matters.

$$d_{\text{Jaccard}}(A,B) = 1 - \frac{|A\cap B|}{|A\cup B|} \quad\text{(presence/absence)}, \tag{18.3}$$

$$d_{\text{BC}}(\mathbf{x},\mathbf{y}) = \frac{\sum_k |x_k - y_k|}{\sum_k (x_k + y_k)} \quad\text{(abundance, ecology)}, \tag{18.4}$$

$$d_{\text{Aitchison}}(\mathbf{x},\mathbf{y}) = \big\|\operatorname{clr}(\mathbf{x}) - \operatorname{clr}(\mathbf{y})\big\|_2
\quad\text{(compositions; see Topic 26).} \tag{18.5}$$

where $A$ and $B$ are sets (for example the taxa present in two samples),
$|A \cap B|$ the number in both, $|A \cup B|$ the number in either, BC is
Bray-Curtis dissimilarity on non-negative abundances, and
$\operatorname{clr}(\mathbf{x}) = \log(\mathbf{x}/g(\mathbf{x}))$ the centred
log-ratio, with $g(\mathbf{x})$ the geometric mean of the entries.

There is an important identity linking Euclidean distance to correlation for
standardised vectors:

$$d^2_{\text{Euclid}}(\mathbf{z}_x,\mathbf{z}_y) = 2(p-1)\big(1 - r_{xy}\big), \tag{18.6}$$

where $\mathbf{z}_x, \mathbf{z}_y$ are the two profiles each standardised to
mean 0 and SD 1 across their $p$ entries, and $r_{xy}$ the correlation of the
original profiles.

So clustering z-scored features by Euclidean distance *is* clustering by
correlation. Knowing this prevents a lot of confused method-shopping.

**The curse of dimensionality.** As $p \to \infty$ with independent features,

$$\frac{\max_j d(\mathbf{x},\mathbf{x}_j) - \min_j d(\mathbf{x},\mathbf{x}_j)}{\min_j d(\mathbf{x},\mathbf{x}_j)} \to 0. \tag{18.7}$$

where $\mathbf{x}$ is a query point, $\mathbf{x}_j$ the other points, and
$d$ the Euclidean distance: the gap between the farthest and the nearest
neighbour shrinks relative to the nearest distance. Beyer et al. (1999) proved
this for a broad set of conditions.[^beyer]

![Distance concentration](../figures/topics/t18_distance_concentration.png)

*As the number of features grows, the nearest and farthest neighbours become almost equally far (left); with 1,000 features all distances pile up near the average (right).*

All points become equidistant, and "nearest neighbour" loses meaning. This is one
reason why [scRNA-seq](../terms/single-cell-data.md) analyses usually compute neighbours from a few dozen PCs and not
from 20,000 genes.

**Hierarchical clustering.** All standard linkages are special cases of the
Lance-Williams update, which gives the distance from a merged cluster
$(i\cup j)$ to $k$:

$$d_{(ij),k} = \alpha_i d_{ik} + \alpha_j d_{jk} + \beta d_{ij} + \gamma|d_{ik}-d_{jk}|. \tag{18.8}$$

where $d_{ik}$ is the distance between clusters $i$ and $k$, and
$\alpha_i, \alpha_j, \beta, \gamma$ (gamma) constants that define the linkage:
single linkage uses $\alpha_i = \alpha_j = 1/2$, $\beta = 0$, $\gamma = -1/2$
(giving $\min(d_{ik}, d_{jk})$); complete linkage the same with $\gamma = +1/2$
(giving the max); average linkage $\alpha_i = n_i/(n_i+n_j)$, $\beta = \gamma = 0$.

| Linkage | Behaviour | Typical use |
|---|---|---|
| Single | Chaining; finds elongated shapes | Rarely useful for omics |
| Complete | Compact, equal-diameter clusters | Default for sample heatmaps |
| Average (UPGMA) | Between the two | Phylogenetics, microbiome |
| Ward.D2 | Minimises within-cluster SS | Spherical clusters; **requires Euclidean** |

Ward's criterion minimises the increase in error sum of squares:

$$\Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\|\bar{\mathbf{x}}_i - \bar{\mathbf{x}}_j\|^2. \tag{18.9}$$

where $\Delta_{ij}$ is the increase in within-cluster sum of squares caused by
merging clusters $i$ and $j$, $n_i, n_j$ their sizes, and
$\bar{\mathbf{x}}_i, \bar{\mathbf{x}}_j$ their centroids. In R, `ward.D2`
implements this on ordinary `dist()` output, while `ward.D` implements it only
when given *squared* distances; passing ordinary distances to `ward.D` is a
common and silent error.

**[k-means](../terms/k-means-and-silhouette.md)** minimises within-cluster sum of squares:

$$\min_{C_1,\dots,C_K}\sum_{k=1}^{K}\sum_{i\in C_k}\|\mathbf{x}_i - \boldsymbol\mu_k\|^2,
\qquad \boldsymbol\mu_k = \frac{1}{|C_k|}\sum_{i\in C_k}\mathbf{x}_i. \tag{18.10}$$

where $C_1, \dots, C_K$ are the $K$ clusters (sets of points), $|C_k|$ the
number of points in cluster $k$, and $\boldsymbol\mu_k$ its centroid.

![Clustering finds clusters](../figures/glossary/clustering.png)

*k-means with $K = 3$ on data with three groups (left) and on data with no groups at all (right): it returns three clusters either way.*

Lloyd's algorithm converges to a *local* optimum, so results depend on
initialisation: use k-means++ and `nstart >= 25`. k-means implicitly assumes
spherical, equally-sized clusters and is only meaningful with Euclidean
distance. Use PAM/k-medoids for arbitrary dissimilarities.

**Choosing $K$.**

*Silhouette*, for point $i$ with mean within-cluster distance $a(i)$ and mean
distance to the nearest other cluster $b(i)$:

$$s(i) = \frac{b(i)-a(i)}{\max\{a(i),b(i)\}} \in [-1,1]. \tag{18.11}$$

*Gap statistic*, comparing to a null of no structure:

$$\mathrm{Gap}(K) = \mathbb{E}^{*}\big[\log W_K\big] - \log W_K, \tag{18.12}$$

with $W_K$ the pooled within-cluster dispersion and the [expectation](../terms/expected-value.md) taken over
[uniform](../terms/uniform-distribution.md) reference data in the bounding box of the PCA-rotated data. Select the
smallest $K$ with $\mathrm{Gap}(K) \ge \mathrm{Gap}(K+1) - s_{K+1}$.

*Stability* is the most honest criterion for biology: subsample 80% of units
$B$ times, recluster, and measure the co-clustering frequency of each pair.
Unstable clusters should not be named cell types.

**Graph-based clustering** (Louvain/Leiden) maximises modularity

$$Q = \frac{1}{2m}\sum_{i,j}\left(A_{ij} - \frac{k_ik_j}{2m}\right)\delta(c_i,c_j), \tag{18.13}$$

where $A_{ij}$ is 1 if cells $i$ and $j$ are joined by an edge in the
nearest-neighbour graph (0 otherwise), $k_i = \sum_j A_{ij}$ the degree of cell
$i$, $m$ the total number of edges, $c_i$ the community cell $i$ is assigned to,
and $\delta(c_i, c_j)$ equal to 1 when $i$ and $j$ share a community (0
otherwise). $k_i k_j / 2m$ is the number of edges expected between $i$ and $j$
if edges were placed at random with the same degrees, so $Q$ compares observed
within-community edges to a degree-preserving null. The *resolution*
parameter multiplies that null term: larger values give more, smaller
communities.
Resolution is a free parameter that *determines* the number of clusters; there is
no "correct" resolution, so report sensitivity across a range. Use Leiden over
Louvain: Louvain can return internally disconnected communities.[^traag] Kiselev et
al. (2019) review these choices for single cells.[^kiselev]

**t-SNE and UMAP are visualisations, not analyses.** t-SNE minimises

$$\mathrm{KL}(P\|Q) = \sum_{i\ne j} p_{ij}\log\frac{p_{ij}}{q_{ij}}, \qquad
q_{ij} \propto \big(1+\|\mathbf{y}_i-\mathbf{y}_j\|^2\big)^{-1}. \tag{18.14}$$

where $p_{ij}$ is how similar cells $i$ and $j$ are in the original space (a
[Gaussian](../terms/normal-distribution.md) kernel on their distance, scaled so each cell has a fixed effective
number of neighbours, the *perplexity*), $\mathbf{y}_i$ the 2-D position of cell
$i$ in the plot, $q_{ij}$ the similarity in the plot (a heavy-tailed Student-t
kernel), $P$ and $Q$ the collections of all $p_{ij}$ and $q_{ij}$, and
$\mathrm{KL}$ the [Kullback-Leibler divergence](../terms/kullback-leibler-divergence.md), a non-negative measure of how
different $Q$ is from $P$ (0 only if they are equal).

The asymmetric KL in (18.14) penalises putting near points far apart far more
than far points near, so **local structure is preserved and global distances are
not**. Consequences that are routinely violated in figures:

- Between-cluster distances are meaningless.
- Cluster sizes/areas are meaningless.
- Results depend on perplexity, seed, initialisation, and the number of PCs.
- Apparent gaps can be artefacts of the optimisation.

Chari and Pachter (2023) measured how much such plots distort distances and
neighbours in single-cell data, and advise against using them for conclusions.[^chari]
Report the seed and every parameter, and never quantify anything on [embedding](../terms/embedding.md)
coordinates.

**Double dipping.** Defining clusters from the data and then testing for
differences between those clusters using the same features and same data
produces small [p-values](../terms/p-value.md) even when the data are a single homogeneous Gaussian.
**Clustering one half of the cells and testing the other half does not repair
this.** The cells of the second half must still be given labels, and they get them
from the same genes that are then tested.[^gao] What helps:

- test features that played no part in the clustering and are independent of
  those that did;
- a test that takes the clustering into account (Gao et al. 2024 for the
  difference between two cluster means, Zhang et al. 2019 for single genes);[^zhang]
- compare *conditions* within a cluster, not clusters with each other, with
  one value per donor (Topic 21).

## Decision rules

1. Pick the distance from the measurement scale: (18.4)/(18.5) for compositions,
   (18.2) for profile shape, (18.3) for binary, Euclidean on a
   variance-stabilised scale otherwise.
2. Cluster in a reduced space (top PCs) for high-dimensional data (18.7).
3. Report $K$-selection evidence *and* stability, not just a coloured plot.
4. Never test the features that defined the clusters as if the labels had come
   from outside. New cells do not change this.

## Why this topic matters

Learn how distance definitions, transformations, feature selection, and algorithm settings determine apparent biological groups. Clustering is exploratory unless stability and external evidence support the inferred structure.

### What it covers

- Euclidean, Manhattan, correlation, cosine, Jaccard, Bray-Curtis, and Aitchison distances.
- Hierarchical clustering and linkage criteria.
- k-means, partitioning around medoids, graph clustering, and [mixture models](../terms/mixture-model-and-em.md).
- Cluster-number selection and stability.
- Silhouette scores and internal versus external validation.
- t-SNE and UMAP as neighbourhood visualizations.
- Stochasticity, parameter sensitivity, and seed dependence.
- Consensus clustering and [bootstrap](../terms/bootstrap.md) stability.
- Double dipping when clusters are defined and tested on the same features.
- Batch-driven clusters and sample imbalance.

### Data to practise on

- Bulk expression profiles.
- Single-cell expression or cytometry data.
- Microbiome compositions using appropriate distances.
- Binary mutation profiles.

### What you should be able to decide

- Choose a distance compatible with the measurement scale.
- Treat t-SNE/UMAP proximity and cluster boundaries as exploratory.
- Evaluate stability across preprocessing choices, seeds, and resamples.
- Avoid interpreting technical clusters as cell types or disease subtypes.

## Sources

[^beyer]: Beyer K, Goldstein J, Ramakrishnan R, Shaft U (1999). When is "nearest neighbor" meaningful? *Database Theory - ICDT'99*, 217-235. [doi](https://doi.org/10.1007/3-540-49257-7_15)
[^traag]: Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233. [doi](https://doi.org/10.1038/s41598-019-41695-z)
[^kiselev]: Kiselev VY, Andrews TS, Hemberg M (2019). Challenges in unsupervised clustering of single-cell RNA-seq data. *Nature Reviews Genetics* 20:273-282. [doi](https://doi.org/10.1038/s41576-018-0088-9)
[^chari]: Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
[^gao]: Gao LL, Bien J, Witten D (2024). Selective inference for hierarchical clustering. *Journal of the American Statistical Association* 119(545):332-342. [doi](https://doi.org/10.1080/01621459.2022.2116331)
[^zhang]: Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 17: Principal component analysis](topic-17-principal-component-analysis.md) | Next: [Topic 51: Mixtures, the EM algorithm, and information](topic-51-mixtures-the-em-algorithm-and-information.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
