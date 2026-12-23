# Topic 61: Shotgun metagenomics

**Notebook:** `61` [Python](../../statsPy/notebooks/bioinformatics/61_shotgun_metagenomics.ipynb) | [R](../../statsR/notebooks/bioinformatics/61_shotgun_metagenomics.Rmd), step 62 of 74 in the [reading order](../guide/reading-order.md).

## The question

Shotgun sequencing reads random pieces of all DNA in a sample. Which species,
genomes and functions are there, and which finds are false?

## Key equations

**Reads and genome size.** With $c_k$ cells of species $k$ and a genome of
$G_k$ bases,

$$\text{share of the reads}_k = \frac{c_k\,G_k}{\sum_j c_j\,G_j}. \tag{61.1}$$

Divide by $G_k$ to get shares of cells. Some programs report shares of reads,
others shares of cells. Mixing them leads to wrong conclusions.[^sunz]

**Coverage.** With $N$ reads of $R$ bases from a genome of $G$ bases,

$$C = \frac{N R}{G}, \qquad \text{share of the genome seen} \approx 1 - e^{-C}. \tag{61.2}$$

$e^{-C}$ is the [Poisson](../terms/poisson-distribution.md) chance that no read
covers a base. To see 95% of a genome, $C$ must be 3.

![How much of a genome is seen](../figures/topics/t61_coverage.png)

*A ten times rarer species needs ten times more reads.*

**Quality of a genome from a bin.** With $M$ marker genes that a genome has
exactly once, and $n_m$ copies of marker $m$ in the bin,

$$\text{completeness} = \frac{1}{M}\sum_m I(n_m \ge 1), \tag{61.3}$$

$$\text{contamination} = \frac{1}{M}\sum_m \max(n_m - 1,\ 0), \tag{61.4}$$

where $I(\cdot)$ is 1 if the condition is true, else 0. This is a simple form
of the idea in CheckM.[^checkm] The usual standard: high quality means
completeness above 90% and contamination below 5%, medium means at least 50%
and below 10%.[^mimag]

## Decision rules

1. A species that is not in the database gets no name, or the name of a
   relative. In 154,723 genomes from human samples, 77% of the species had no
   public genome before.[^pasolli]
2. Look where the reads lie. Many reads on a small part of a genome are a
   false find.[^uniq]
3. Remove human reads carefully, and say how many remain. Human reads counted
   as bacteria have overturned a well-known finding.[^gihawi]
4. For counting common species, 0.5 million reads can be enough.[^shallow] For
   genomes of rare species, use (61.2).
5. Report completeness and contamination for every genome from a bin.
6. Compare a [correlation](../terms/correlation.md) between guessed and measured
   functions with a shuffled version. It can be high for the wrong sample
   too.[^suns]
7. The table of counts is [compositional](../terms/compositional-data.md): all of
   [Topic 26](topic-26-microbiome-and-compositional-data.md) applies.

## Why this topic matters

**The decision it supports:** 16S or shotgun, how many reads, and which finds
to believe.

**What goes wrong without it:** bacteria that were never in the sample, large
genomes reported as common species, and mixed genomes described as new species.

An overview of the whole way is given by Quince et al.[^quince]

## Sources

[^sunz]: Sun Z, et al. (2021). Challenges in benchmarking metagenomic profilers. *Nature Methods* 18(6):618-626. [doi](https://doi.org/10.1038/s41592-021-01141-3)
[^checkm]: Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW (2015). CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome Research* 25(7):1043-1055. [doi](https://doi.org/10.1101/gr.186072.114)
[^mimag]: Bowers RM, et al. (2017). Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea. *Nature Biotechnology* 35(8):725-731. [doi](https://doi.org/10.1038/nbt.3893)
[^pasolli]: Pasolli E, et al. (2019). Extensive unexplored human microbiome diversity revealed by over 150,000 genomes from metagenomes spanning age, geography, and lifestyle. *Cell* 176(3):649-662. [doi](https://doi.org/10.1016/j.cell.2019.01.001)
[^uniq]: Breitwieser FP, Baker DN, Salzberg SL (2018). KrakenUniq: confident and fast metagenomics classification using unique k-mer counts. *Genome Biology* 19:198. [doi](https://doi.org/10.1186/s13059-018-1568-0)
[^gihawi]: Gihawi A, et al. (2023). Major data analysis errors invalidate cancer microbiome findings. *mBio* 14(5):e01607-23. [doi](https://doi.org/10.1128/mbio.01607-23)
[^shallow]: Hillmann B, et al. (2018). Evaluating the information content of shallow shotgun metagenomics. *mSystems* 3(6):e00069-18. [doi](https://doi.org/10.1128/mSystems.00069-18)
[^suns]: Sun S, Jones RB, Fodor AA (2020). Inference-based accuracy of metagenome prediction tools varies across sample types and functional categories. *Microbiome* 8:46. [doi](https://doi.org/10.1186/s40168-020-00815-y)
[^quince]: Quince C, Walker AW, Simpson JT, Loman NJ, Segata N (2017). Shotgun metagenomics, from sampling to analysis. *Nature Biotechnology* 35(9):833-844. [doi](https://doi.org/10.1038/nbt.3935)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 60: From reads to species: OTUs and ASVs](topic-60-from-reads-to-species-otus-and-asvs.md) | Next: [Topic 27: Spatial transcriptomics and spatial omics](topic-27-spatial-transcriptomics-and-spatial-omics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
