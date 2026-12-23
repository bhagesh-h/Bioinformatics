# Hypergeometric distribution

**In words.** The number of "marked" items you get when drawing without
replacement from a finite collection. It is the null distribution behind
gene-set over-representation: how many pathway genes would land in your list
of significant genes by chance.

**Formula.**

$$\Pr(X = k) = \frac{\binom{K}{k}\binom{N-K}{n-k}}{\binom{N}{n}},\qquad \mathbb{E}[X] = n\frac{K}{N}$$

where $N$ is the total number of genes, $K$ the number in the pathway, $n$ the
number of significant genes, and $k$ the overlap.

**Example.** $N = 20{,}000$ genes, $K = 150$ in a pathway, $n = 300$
significant: you expect $300 \times 150/20{,}000 = 2.25$ overlapping genes by
chance. Seeing 12 is far in the tail.

**In code.**

| Python | R |
|---|---|
| `st.hypergeom.sf(12 - 1, 20000, 150, 300)` | `phyper(12 - 1, 150, 20000 - 150, 300, lower.tail = FALSE)` |

**Where it appears.** [Topic 29](../topics/topic-29-functional-enrichment-and-pathway-statistics.md) eq. (29.1); module `29`.
