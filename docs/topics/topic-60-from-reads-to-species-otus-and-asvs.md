# Topic 60: From reads to species: OTUs and ASVs

**Notebook:** `60` [Python](../../statsPy/notebooks/bioinformatics/60_reads_to_species.ipynb) | [R](../../statsR/notebooks/bioinformatics/60_reads_to_species.Rmd), step 61 of 74 in the [reading order](../guide/reading-order.md).

## The question

A sequencer returns short pieces of text, and some of them are wrong. How do
they become a table with bacteria and counts, and which bacteria in the table
are not real?

## Key equations

**Perfect reads.** With an error probability $e$ per base and reads of $L$ bases,

$$P(\text{perfect read}) = (1 - e)^L. \tag{60.1}$$

With $e = 0.004$ and $L = 240$ only 38% of the reads are perfect. In the
simulation of Module 60, 9,200 reads of ten species contain more than 4,500
different sequences.

**[OTU](../terms/operational-taxonomic-unit.md) or [ASV](../terms/amplicon-sequence-variant.md).** An OTU is a group of sequences that are at least 97%
identical. An ASV is one exact sequence that is too common to be an error. A
common sequence with $n$ reads creates a sequence that differs from it at $d$
positions, by mistake, in

$$\lambda = n\,(1 - e)^{L - d}\left(\frac{e}{3}\right)^{d} \tag{60.2}$$

reads on average, where $e/3$ is the chance of one certain wrong base. The
number of such reads $X$ is close to [Poisson](../terms/poisson-distribution.md), and a sequence with $a$ reads
has the [p-value](../terms/p-value.md) $P(X \ge a)/P(X \ge 1)$. This is a
simple version of the idea in DADA2.[^dada]

![Real sequences and errors](../figures/topics/t60_asv.png)

*Each dot is one different sequence. The dashed line is the limit from (60.2) for neighbours of the most common sequence. The errors stay below it, the real sequences are far above.*

**Reads are not cells.** With $c_k$ cells and $g_k$ copies of the [16S gene](../terms/16s-rrna-gene.md) in
each cell of species $k$,

$$\text{share}_k = \frac{c_k\,g_k}{\sum_j c_j\,g_j}. \tag{60.3}$$

The number of copies goes from 1 to about 15.[^kembel] For many species it is not
known, and correcting with guesses is not advised.[^louca]

**Contamination.** With $C$ the DNA from the kit and $D$ the DNA of the sample,

$$\text{share of contamination} = \frac{C}{C + D}. \tag{60.4}$$

On the log scale it falls with slope $-1$ when $D$ is much larger than $C$.

**[UniFrac](../terms/unifrac.md).** The sums go over the branches $i$ of the family tree, $b_i$ is
the length of a branch, $x_i$ and $y_i$ are the shares of the reads of the two
samples below it, and $I(\cdot)$ is 1 if the condition is true, else 0:

$$U = \frac{\sum_i b_i\,\lvert I(x_i > 0) - I(y_i > 0)\rvert}{\sum_i b_i\,I(x_i + y_i > 0)} \quad \text{(unweighted)}, \tag{60.5}$$

$$W = \frac{\sum_i b_i\,\lvert x_i - y_i\rvert}{\sum_i b_i\,(x_i + y_i)} \quad \text{(weighted)}. \tag{60.6}$$

Unweighted asks who is there, weighted asks how much of each. The same data
can give very different answers.[^weighted]

## Decision rules

1. Use ASVs for new data: they mean the same in every study.[^asv] But one
   genome can give several ASVs.[^split]
2. The 97% limit is old. For a short piece of the gene the best limit is close
   to 100%.[^edgar]
3. Remove [chimeras](../terms/chimeric-sequence.md). They look like new species.[^haas]
4. Names: state the database and set a limit for the confidence. Short pieces
   of the gene rarely separate species.[^johnson]
5. Sequence [negative controls](../terms/negative-control.md) and measure the DNA amount in every study.
   Contamination takes over when the sample has little DNA.[^salter]
6. Call a bacterium a contaminant if its share falls with more DNA, or if it
   appears in the negative controls.[^decontam]

## Why this topic matters

**The decision it supports:** whether a bacterium in a table is real, and
what its number means.

**What goes wrong without it:** sequencing errors counted as rare species, and
bacteria from the laboratory reported as a finding. After such a check,
little evidence was left for bacteria that live in the placenta.[^decontam]

Best practice for a whole study is described by Knight et al.[^knight]

## Sources

[^dada]: Callahan BJ, et al. (2016). DADA2: high-resolution sample inference from Illumina amplicon data. *Nature Methods* 13(7):581-583. [doi](https://doi.org/10.1038/nmeth.3869)
[^asv]: Callahan BJ, McMurdie PJ, Holmes SP (2017). Exact sequence variants should replace operational taxonomic units in marker-gene data analysis. *ISME Journal* 11(12):2639-2643. [doi](https://doi.org/10.1038/ismej.2017.119)
[^kembel]: Kembel SW, Wu M, Eisen JA, Green JL (2012). Incorporating 16S gene copy number information improves estimates of microbial diversity and abundance. *PLoS Computational Biology* 8(10):e1002743. [doi](https://doi.org/10.1371/journal.pcbi.1002743)
[^louca]: Louca S, Doebeli M, Parfrey LW (2018). Correcting for 16S rRNA gene copy numbers in microbiome surveys remains an unsolved problem. *Microbiome* 6:41. [doi](https://doi.org/10.1186/s40168-018-0420-9)
[^weighted]: Lozupone CA, Hamady M, Kelley ST, Knight R (2007). Quantitative and qualitative beta diversity measures lead to different insights into factors that structure microbial communities. *Applied and Environmental Microbiology* 73(5):1576-1585. [doi](https://doi.org/10.1128/AEM.01996-06)
[^split]: Schloss PD (2021). Amplicon sequence variants artificially split bacterial genomes into separate clusters. *mSphere* 6(4):e00191-21. [doi](https://doi.org/10.1128/mSphere.00191-21)
[^edgar]: Edgar RC (2018). Updating the 97% identity threshold for 16S ribosomal RNA OTUs. *Bioinformatics* 34(14):2371-2375. [doi](https://doi.org/10.1093/bioinformatics/bty113)
[^haas]: Haas BJ, et al. (2011). Chimeric 16S rRNA sequence formation and detection in Sanger and 454-pyrosequenced PCR amplicons. *Genome Research* 21(3):494-504. [doi](https://doi.org/10.1101/gr.112730.110)
[^johnson]: Johnson JS, et al. (2019). Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. *Nature Communications* 10:5029. [doi](https://doi.org/10.1038/s41467-019-13036-1)
[^salter]: Salter SJ, et al. (2014). Reagent and laboratory contamination can critically impact sequence-based microbiome analyses. *BMC Biology* 12:87. [doi](https://doi.org/10.1186/s12915-014-0087-z)
[^decontam]: Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ (2018). Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data. *Microbiome* 6:226. [doi](https://doi.org/10.1186/s40168-018-0605-2)
[^knight]: Knight R, et al. (2018). Best practices for analysing microbiomes. *Nature Reviews Microbiology* 16(7):410-422. [doi](https://doi.org/10.1038/s41579-018-0029-9)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 26: Microbiome and compositional data](topic-26-microbiome-and-compositional-data.md) | Next: [Topic 61: Shotgun metagenomics](topic-61-shotgun-metagenomics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
