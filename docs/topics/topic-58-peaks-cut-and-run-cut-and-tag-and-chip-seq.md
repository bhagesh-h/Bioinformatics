# Topic 58: Peaks: CUT&RUN, CUT&Tag and ChIP-seq

**Notebook:** `58` [Python](../../statsPy/notebooks/bioinformatics/58_peaks_and_binding.ipynb) | [R](../../statsR/notebooks/bioinformatics/58_peaks_and_binding.Rmd), step 52 of 72 in the [reading order](../guide/reading-order.md).

## The question

Where does a protein or histone mark sit on DNA, is the experiment good
enough to say, do the replicates agree, and what changed between
conditions?

## Key equations

**A bin against its background.** Under the null, the fragment count $X_b$
in bin $b$ is [Poisson](../terms/poisson-distribution.md) with rate $\lambda_b$:

$$p_b = P(X_b \ge x_b \mid \lambda_b) = 1 - \sum_{k=0}^{x_b - 1} \frac{e^{-\lambda_b}\lambda_b^k}{k!}, \tag{58.1}$$

where $x_b$ is the observed count. The [p-values](../terms/p-value.md) are then adjusted with
[Benjamini-Hochberg](../terms/benjamini-hochberg.md), which only controls the [false discovery rate](../terms/false-discovery-rate.md) if the rate
is right.

**The local rate** (MACS):

$$\lambda_{\text{local}} = \max\big(\lambda_{\text{BG}},\ \lambda_{1\text{k}},\ \lambda_{5\text{k}},\ \lambda_{10\text{k}}\big), \qquad \lambda_w = \frac{C_w}{w/s}\cdot\frac{N_{\text{ChIP}}}{N_{\text{control}}}, \tag{58.2}$$

where $\lambda_{\text{BG}}$ is the genome-wide rate per bin, $C_w$ the number
of control fragments in the window of $w$ base pairs around the bin, $s$ the
bin width in base pairs, and $N_{\text{ChIP}}/N_{\text{control}}$ the ratio
of sequencing depths.

**A threshold from the control** (sample swap in MACS; SEACR's idea):

$$\widehat{\text{FDR}}(t) = \frac{\#\{b : \text{control}_b \ge t\}}{\#\{b : \text{target}_b \ge t\}}, \tag{58.3}$$

where $t$ is a signal threshold and both samples have the same background
depth. [Blacklist](../terms/blacklist-and-suspect-list.md) and suspect-list regions are removed first.

**Quality numbers** (ENCODE):

$$\text{FRiP} = \frac{\text{fragments in peaks}}{\text{all mapped fragments}}, \qquad \text{NRF} = \frac{\text{distinct fragment positions}}{\text{all mapped fragments}}. \tag{58.4}$$

ENCODE examines experiments with [FRiP](../terms/frip-and-library-complexity.md) below 1% and aims for NRF above 0.8.

**Duplicates by chance.** $N$ fragments falling at random on $L$ possible
positions leave on average

$$E[\text{distinct}] = L\left(1 - e^{-N/L}\right) \tag{58.5}$$

distinct positions, so in strong CUT&Tag peaks ($N > L$) many duplicates
are real signal.

**Replicate agreement** ([IDR](../terms/irreproducible-discovery-rate.md), simplified). With $z_{i1}, z_{i2}$ the normal
scores of peak $i$'s ranks in the two replicates:

$$(z_{i1}, z_{i2}) \sim \pi_1\, N_2\!\left(\begin{pmatrix}\mu\\\mu\end{pmatrix}, \sigma^2\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix}\right) + \pi_0\, N_2(\mathbf 0, \mathbf I), \qquad \text{idr}_i = \frac{\pi_0 f_0(z_i)}{\pi_0 f_0(z_i) + \pi_1 f_1(z_i)}, \tag{58.6}$$

where $\pi_1 = 1 - \pi_0$ is the reproducible share, $\mu$, $\sigma^2$ and $\rho$
the mean, [variance](../terms/variance.md) and [correlation](../terms/correlation.md) of the reproducible component, and
$f_1$, $f_0$ the two densities. The IDR of a list is the mean idr of its
peaks.

**[Spike-in calibration](../terms/spike-in-normalisation.md):**

$$\tilde K_r = \frac{K_r \cdot c}{S}, \qquad \operatorname{SE}(\log \hat S) \approx \frac{1}{\sqrt S}, \tag{58.7}$$

where $K_r$ is the count in region $r$, $S$ the spike-in read count of the
sample and $c$ a constant shared by all samples.

**[Simes' combined](../terms/simes-method.md) p-value for a region of $m$ windows:**

$$p_{\text{region}} = \min_{i = 1,\dots,m} \frac{m\, p_{(i)}}{i}, \tag{58.8}$$

where $p_{(1)} \le \dots \le p_{(m)}$ are the window p-values in order; BH
is then applied to the region p-values.

## Decision rules

1. Test peaks against a local background from a control (58.2); a
   genome-wide rate turns copy-number gains and open chromatin into peaks.
2. For CUT&RUN and CUT&Tag, remove blacklist and suspect-list regions, then
   set the threshold from the IgG control (58.3).
3. Report FRiP and library complexity (58.4). Before removing duplicates in
   CUT&Tag, compare their rate in peaks with the chance level (58.5).
4. Assess replicates with rank agreement or IDR (58.6) on a relaxed
   candidate list.
5. Use spike-in [calibration](../terms/calibration.md) (58.7) when the whole mark may change between
   conditions; library-size [normalisation](../terms/normalisation.md) hides global changes.
6. Choose regions for differential binding without the group labels
   (filter on the average of all samples), test the counts with the models
   of Topic 20, and combine windows into regions with Simes (58.8).

## Why this topic matters

**The decision it supports:** which peaks to trust, whether an experiment
passes, and which binding changes to report.

**What goes wrong without it:** false peaks from a wrong background,
global changes hidden by normalisation, and differential-binding lists
whose false discovery rate is far above the stated level.

## Sources

- Zhang Y et al. Model-based analysis of ChIP-Seq (MACS). *Genome Biol*
  2008;9:R137.
- Landt SG et al. ChIP-seq guidelines and practices of the ENCODE and
  modENCODE consortia. *Genome Res* 2012;22:1813-31.
- Meers MP, Tenenbaum D, Henikoff S. [Peak calling](../terms/peak-calling.md) by Sparse [Enrichment](../terms/gene-set-and-enrichment.md)
  Analysis for CUT&RUN chromatin profiling (SEACR). *Epigenetics Chromatin*
  2019;12:42.
- Meers MP et al. Improved CUT&RUN chromatin profiling tools. *eLife*
  2019;8:e46314.
- Amemiya HM, Kundaje A, Boyle AP. The ENCODE Blacklist. *Sci Rep*
  2019;9:9354.
- Nordin A et al. The CUT&RUN suspect list of problematic regions of the
  genome. *Genome Biol* 2023;24:185.
- Lun ATL, Smyth GK. csaw: a Bioconductor package for differential binding
  analysis of ChIP-seq data using sliding windows. *Nucleic Acids Res*
  2016;44:e45.
- Ross-Innes CS et al. Differential oestrogen receptor binding is
  associated with clinical outcome in breast cancer (DiffBind). *Nature*
  2012;481:389-93.
- Murray JD et al. Systematic benchmarking of CUT&Tag improves the
  reliability and reproducibility of chromatin analysis. *Cell Rep Methods*
  2026.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 23: DNA methylation and epigenomics](topic-23-dna-methylation-and-epigenomics.md) | Next: [Topic 24: Genotypes, GWAS, and statistical genetics](topic-24-genotypes-gwas-and-statistical-genetics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
