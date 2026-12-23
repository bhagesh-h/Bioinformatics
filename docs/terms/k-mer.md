# k-mer

**In words.** A word of $k$ letters cut out of a sequence. Programs compare the words of a read with
the words of all known genomes. That is much faster than comparing whole sequences.

**Formula.** a sequence of $L$ bases contains $L - k + 1$ words.

**Example.** A read of 100 bases contains 80 words of 21 bases.

**Where it appears.** [Topic 61](../topics/topic-61-shotgun-metagenomics.md); module `61`.
