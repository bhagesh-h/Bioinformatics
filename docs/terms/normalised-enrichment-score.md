# Normalised enrichment score

**In words.** GSEA's enrichment score divided by the set's own permutation
scores of the same sign, so that sets of different sizes and correlation
can be compared. The genes ranked before the peak of the running sum are
the leading edge, the genes that drive the score.

**Formula.**

$$\mathrm{NES}_S = \frac{\mathrm{ES}_S}{\operatorname{mean}\{\mathrm{ES}_{S,b} : \operatorname{sign}(\mathrm{ES}_{S,b}) = \operatorname{sign}(\mathrm{ES}_S)\}},$$

where $\mathrm{ES}_{S,b}$ is set $S$'s score in label permutation $b$ (absolute
values for negative scores).

**Example.** A co-regulated null set had a raw ES almost as large as a
truly changed set, but a much smaller NES, because its permutation scores
are wide.

**Where it appears.** [Topic 29](../topics/topic-29-functional-enrichment-and-pathway-statistics.md), eqs. (29.6)-(29.7); module `29`; see also
[gene set and enrichment](gene-set-and-enrichment.md).
