# Amplicon sequence variant

**In words.** Short: ASV. One exact sequence that was read too often to be a sequencing error. It
means the same in every study. It is not the same as a species: one genome can
contain several.

**Formula.** expected reads by mistake $\lambda = n(1-e)^{L-d}(e/3)^d$, where $n$ is the number of reads of the common sequence, $e$ the error probability per base, $L$ the length and $d$ the number of different bases.

**Example.** A sequence with 900 reads creates one certain neighbour less than once on average (0.46). Seeing it 60 times means it is real.

**Where it appears.** [Topic 60](../topics/topic-60-from-reads-to-species-otus-and-asvs.md) eq. (60.2); module `60`; see also [operational taxonomic unit](operational-taxonomic-unit.md).
