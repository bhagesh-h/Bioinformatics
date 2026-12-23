# Topic 29: Functional enrichment and pathway statistics

**Notebook:** `29` [Python](../../statsPy/notebooks/bioinformatics/29_gene_set_enrichment.ipynb) | [R](../../statsR/notebooks/bioinformatics/29_gene_set_enrichment.Rmd), step 64 of 74 in the [reading order](../guide/reading-order.md).

## The question

Your gene list is enriched for "immune response". Against what background, under
which [null hypothesis](../terms/null-and-alternative-hypothesis.md), and does gene-gene [correlation](../terms/correlation.md) invalidate the [p-value](../terms/p-value.md)?
(Usually, yes.)[^gsea1][^gsea2]

## Key equations

**Over-representation analysis (ORA).** With $N$ genes in the universe, $K$ in
the pathway, $n$ in your list and $k$ in the overlap, the null of random
selection gives the [hypergeometric](../terms/hypergeometric-distribution.md) distribution:

$$\Pr(X = k) = \frac{\binom{K}{k}\binom{N-K}{n-k}}{\binom{N}{n}}, \qquad
p = \Pr(X \ge k) = \sum_{x=k}^{\min(n,K)}\Pr(X=x). \tag{29.1}$$

(Equation (29.1) is Fisher's exact test on the $2\times2$ overlap table.) Three
ways ORA goes wrong:

1. **The universe $N$.** It must be the set of genes *that could have been
   detected and tested* - not all annotated genes in the genome. Using the whole
   genome when you tested 12,000 expressed genes makes every p-value too
   *small*: a larger $N$ shrinks the expected overlap $nK/N$, so the observed
   overlap looks more extreme than it is. In a survey of 186 papers, 95% of the analyses with this
   method had no suitable background list or did not describe it.[^survey]
2. **The threshold.** A gene at $q = 0.051$ contributes nothing while one at
   $q = 0.049$ contributes fully. ORA discards the ranking.
3. **Detectability [bias](../terms/bias.md).** Long, highly expressed genes are more likely to reach
   significance. Pathways enriched for long genes (e.g. neuronal, ECM) come out
   significant in many RNA-seq screens unless you correct for it (GOseq[^goseq]).

**Competitive vs self-contained nulls.** This distinction determines what your
p-value means:

$$H_0^{\text{self}}: \text{no gene in the set is associated with the phenotype}, \tag{29.2}$$

$$H_0^{\text{comp}}: \text{genes in the set are no more associated than genes outside it}. \tag{29.3}$$

where $H_0^{\text{self}}$ and $H_0^{\text{comp}}$ are the self-contained and
competitive null hypotheses.

Permuting **sample labels** tests (29.2); permuting **gene labels** tests (29.3).
They answer different questions and can disagree.[^goeman] GSEA's classic [permutation](../terms/permutation-test.md) is
over samples but its null distribution is built across [gene sets](../terms/gene-set-and-enrichment.md), which makes it
a hybrid - one reason its p-values have been criticised.

**GSEA enrichment score.** With genes ranked by a statistic $r_g$, walk the
ranked list and accumulate:

$$\mathrm{ES} = \max_{i}\left|\ \sum_{g_j \in S,\ j\le i}\frac{|r_j|^{w}}{N_R}
\;-\; \sum_{g_j \notin S,\ j\le i}\frac{1}{N - N_S}\ \right|, \quad
N_R = \sum_{g_j\in S}|r_j|^{w}. \tag{29.4}$$

where $S$ is the gene set, $N$ the number of genes ranked, $N_S$ the number in
the set, $g_j$ the gene at rank $j$, $r_j$ its statistic, $w$ a weight exponent,
and $N_R$ a normaliser that makes the in-set steps sum to 1. Walking down the
list, the running sum goes up at each set member and down at each non-member;
ES is its largest excursion from 0.

![GSEA running sum](../figures/topics/t29_gsea.png)

*Walking down 2,000 ranked genes, the running sum steps up at each member of the set (middle strip) and down otherwise; the peak is the enrichment score.*

With $w = 0$ this is a Kolmogorov-Smirnov statistic; $w = 1$ (the default) weights
by effect magnitude.

**Normalised score and [FDR](../terms/false-discovery-rate.md).** ES depends on the set's size and on how its
genes move together, so GSEA divides it by the set's own permutation values
of the same sign:

$$\mathrm{NES}_S = \frac{\mathrm{ES}_S}{\operatorname{mean}\{\mathrm{ES}_{S,b} : \operatorname{sign}(\mathrm{ES}_{S,b}) = \operatorname{sign}(\mathrm{ES}_S)\}}, \tag{29.6}$$

where $\mathrm{ES}_{S,b}$ is the score of set $S$ in label permutation
$b = 1, \dots, B$ (the mean is of absolute values when the sign is negative).
For a positive score $\nu$, the FDR compares the permutation [NES](../terms/normalised-enrichment-score.md) of all
sets with the observed NES of all sets:

$$\mathrm{FDR}(\nu) = \frac{\#\{\mathrm{NES}_{S,b} \ge \nu\} \,/\, \#\{\mathrm{NES}_{S,b} \ge 0\}}{\#\{\mathrm{NES}_S \ge \nu\} \,/\, \#\{\mathrm{NES}_S \ge 0\}}, \tag{29.7}$$

and the mirror image for negative scores. The **leading edge** is the
set's genes ranked before the peak of the running sum. The GSEA authors
suggest FDR below 0.25 for exploratory work, because permutation with few
samples has little [power](../terms/power.md); such a list accepts about one false lead in four.

**Inter-gene correlation destroys the naive null.** Genes in a pathway are
co-regulated, so they are not independent draws. The [variance](../terms/variance.md) of the mean
statistic in a set of $m$ correlated genes is inflated by exactly the design
effect (1.8):

$$\mathrm{VIF} = 1 + (m-1)\bar\rho, \tag{29.5}$$

where $\bar\rho$ is the mean pairwise inter-gene correlation. With $m = 100$ and
a modest $\bar\rho = 0.05$, $\mathrm{VIF} \approx 5.95$ - the naive test
statistic is inflated by $\sqrt{5.95} \approx 2.4$. **`CAMERA` estimates
$\bar\rho$ from the data and divides it out**, which is the most important
reason to prefer it over an uncorrected competitive test. In the simulation of Module 29 the
uncorrected test called unchanged sets of co-regulated genes in about 6 of 10 studies. Note that (29.5) is
the *same* formula as (1.8) and (21.x): correlated units, whether cells in a
donor or genes in a pathway, always inflate variance the same way.

**Rotation tests (ROAST[^roast])** give a self-contained test valid for small samples by
rotating [residual](../terms/residual.md) vectors instead of permuting labels, which works when there are
too few samples for permutation to have resolution ($n = 3$ per group gives only
$\binom{6}{3} = 20$ permutations, so the minimum p-value is $0.05$).

**Multiplicity across pathways.** GO has ~20,000 terms in a deeply nested
hierarchy, so tests are massively redundant - a significant child term drags its
parents along. [BH](../terms/benjamini-hochberg.md) across terms is the minimum; better, report leading-edge genes,
collapse redundant terms (semantic similarity [clustering](../terms/clustering.md), as in REVIGO[^revigo]), and show the overlap
structure.[^reimand] The 50 hallmark sets were built to have little redundancy.[^hallmark]

**Which method?** Comparisons of 10 methods on 75 datasets[^benchmark] and of 13 methods[^nguyen]
found no perfect one. Gene sets can also show small, coordinated changes that no single gene
shows, as in the muscle of people with diabetes.[^mootha]

**Identifier and annotation versioning.** Gene symbols change (and Excel still
converts `SEPT7` to a date; about one in five papers with gene lists in Excel files had such
errors[^excel]). Map to stable identifiers (Ensembl/Entrez), record
the annotation database version, and report how many genes failed to map -
unmapped genes silently shrink the universe.

## Decision rules

1. Prefer ranked/competitive tests using the full statistic vector over
   threshold-based ORA.
2. Define the universe as the tested, detectable genes.
3. Use a method that accounts for inter-gene correlation (29.5).
4. Correct for detectability bias (gene length, probe number, expression level).
5. Report leading-edge genes and set overlap, and record annotation versions.
6. Compare sets by NES (29.6), not ES, and treat a GSEA FDR below 0.25
   (29.7) as exploratory.

## Why this topic matters

Learn how pathway results inherit assumptions and biases from feature selection, gene universes, ranking statistics, gene-gene correlation, annotation databases, and [multiple testing](../terms/multiple-testing.md). Current Bioconductor workflows support over-representation, competitive gene-set tests such as CAMERA, rotation tests, and preranked enrichment.[^44][^45]

### What it covers

- Over-representation analysis versus ranked enrichment.
- Competitive versus self-contained null hypotheses.
- Gene universe and detectability bias.
- Gene-set size and overlapping pathways.
- Directional versus non-directional effects.
- Inter-gene correlation.
- Ranking by [test statistic](../terms/test-statistic.md), signed effect, or p-value-derived scores.
- Permutation of genes versus samples.
- Multiple testing across pathways.
- Redundancy reduction and network-based interpretation.
- Annotation versioning and identifier mapping.
- Cell-type-specific and multi-contrast enrichment.

### Data to practise on

- Full ranked differential-expression statistics.
- A pre-specified set of discovered genes plus an explicit tested-gene universe.
- [CpG](../terms/cpg.md), peak, or protein statistics mapped to genes.
- Multiple condition [contrasts](../terms/contrast.md).

### What you should be able to decide

- Choose a test whose null hypothesis matches the biological claim.
- Prefer complete ranked statistics when thresholded gene lists discard useful information.
- Correct for feature-to-gene mapping and detectability biases.
- Report pathway redundancy and leading features rather than treating pathway names as independent discoveries.

## Real data to try

**MSigDB** ([gsea-msigdb.org](https://www.gsea-msigdb.org/gsea/msigdb)) via
`msigdbr`; **GO** via `org.Hs.eg.db` and `GO.db`.

Use the Hallmark collection first: it is curated to reduce the redundancy that
makes GO output so hard to interpret (module 29, section 8).

## Sources

[^44]: [Performing gene set enrichment analyses with sparrow - Bioconductor](https://bioconductor.org/packages//release/bioc/vignettes/sparrow/inst/doc/sparrow.html) - The sparrow package facilitates the use of gene sets in the analysis of high throughput genomics dat...
[^45]: [fgsea: Fast Gene Set Enrichment Analysis - Bioconductor](https://bioconductor.org/packages//release/bioc/manuals/fgsea/man/fgsea.pdf)
[^gsea1]: Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133. [doi](https://doi.org/10.1093/nar/gks461)
[^gsea2]: Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 102(43):15545-15550. [doi](https://doi.org/10.1073/pnas.0506580102)
[^survey]: Wijesooriya K, et al. (2022). Urgent need for consistent standards in functional enrichment analysis. *PLoS Computational Biology* 18(3):e1009935. [doi](https://doi.org/10.1371/journal.pcbi.1009935)
[^goseq]: Young MD, Wakefield MJ, Smyth GK, Oshlack A (2010). Gene ontology analysis for RNA-seq: accounting for selection bias. *Genome Biology* 11:R14. [doi](https://doi.org/10.1186/gb-2010-11-2-r14)
[^goeman]: Goeman JJ, Buhlmann P (2007). Analyzing gene expression data in terms of gene sets: methodological issues. *Bioinformatics* 23(8):980-987. [doi](https://doi.org/10.1093/bioinformatics/btm051)
[^roast]: Wu D, et al. (2010). ROAST: rotation gene set tests for complex microarray experiments. *Bioinformatics* 26(17):2176-2182. [doi](https://doi.org/10.1093/bioinformatics/btq401)
[^revigo]: Supek F, Bosnjak M, Skunca N, Smuc T (2011). REVIGO summarizes and visualizes long lists of gene ontology terms. *PLoS ONE* 6(7):e21800. [doi](https://doi.org/10.1371/journal.pone.0021800)
[^reimand]: Reimand J, et al. (2019). Pathway enrichment analysis and visualization of omics data using g:Profiler, GSEA, Cytoscape and EnrichmentMap. *Nature Protocols* 14(2):482-517. [doi](https://doi.org/10.1038/s41596-018-0103-9)
[^hallmark]: Liberzon A, et al. (2015). The Molecular Signatures Database hallmark gene set collection. *Cell Systems* 1(6):417-425. [doi](https://doi.org/10.1016/j.cels.2015.12.004)
[^benchmark]: Geistlinger L, et al. (2021). Toward a gold standard for benchmarking gene set enrichment analysis. *Briefings in Bioinformatics* 22(1):545-556. [doi](https://doi.org/10.1093/bib/bbz158)
[^nguyen]: Nguyen TM, Shafi A, Nguyen T, Draghici S (2019). Identifying significantly impacted pathways: a comprehensive review and assessment. *Genome Biology* 20:203. [doi](https://doi.org/10.1186/s13059-019-1790-4)
[^mootha]: Mootha VK, et al. (2003). PGC-1alpha-responsive genes involved in oxidative phosphorylation are coordinately downregulated in human diabetes. *Nature Genetics* 34(3):267-273. [doi](https://doi.org/10.1038/ng1180)
[^excel]: Ziemann M, Eren Y, El-Osta A (2016). Gene name errors are widespread in the scientific literature. *Genome Biology* 17:177. [doi](https://doi.org/10.1186/s13059-016-1044-7)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 27: Spatial transcriptomics and spatial omics](topic-27-spatial-transcriptomics-and-spatial-omics.md) | Next: [Topic 30: Networks and multivariate integration](topic-30-networks-and-multivariate-integration.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
