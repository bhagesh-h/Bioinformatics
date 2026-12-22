# Gene set and enrichment

**In words.** A gene set is a list of genes sharing a function (a pathway).
*Enrichment analysis* asks whether a set is over-represented among your
significant genes, or shifted in your ranked list, more than chance would give.

**Formula.** Over-representation uses the
[hypergeometric distribution](hypergeometric-distribution.md); a p-value for
overlap $k$ is $\Pr(X \ge k)$.

**Where it appears.** [Topic 29](../topics/topic-29-functional-enrichment-and-pathway-statistics.md); module `29`.
