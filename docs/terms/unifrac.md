# UniFrac

**In words.** A distance between two communities that uses the family tree of the species. Two samples
with different but related species are closer than two samples with unrelated species.

**Formula.** (length of the branches that lead to only one of the two samples) / (length of all branches that lead to at least one of them). The weighted version uses the shares of the reads below each branch.

**Example.** Two relatives share a branch of length 4 and have own branches of length 1: $(1+1)/(1+1+4) = 0.33$.

**Where it appears.** [Topic 60](../topics/topic-60-from-reads-to-species-otus-and-asvs.md) eqs. (60.5) and (60.6); module `60`.
