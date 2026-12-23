# Sequencing coverage

**In words.** How many reads lie on average over each base of a genome.

**Formula.** $C = NR/G$, where $N$ is the number of reads, $R$ their length and $G$ the length of the genome. About $1 - e^{-C}$ of the genome is seen at least once.

**Example.** With $C = 1$ only 63% of the genome is seen, with $C = 3$ it is 95%.

**Where it appears.** [Topic 61](../topics/topic-61-shotgun-metagenomics.md) eq. (61.2); module `61`.
