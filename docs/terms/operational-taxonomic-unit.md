# Operational taxonomic unit

**In words.** Short: OTU. A group of similar sequences that is treated like one species. The usual
limit is 97% identical bases. Sequencing errors disappear in the groups, but close
relatives do too.

**Formula.** two sequences of $L$ bases with $d$ different bases are joined if $1 - d/L \ge 0.97$.

**Example.** With 240 bases, sequences with up to 7 different bases end up in one OTU.

**Where it appears.** [Topic 60](../topics/topic-60-from-reads-to-species-otus-and-asvs.md); module `60`; see also [amplicon sequence variant](amplicon-sequence-variant.md).
