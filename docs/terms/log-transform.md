# Log transform

**In words.** Replacing each value by its logarithm. It turns multiplication
into addition, so a doubling is the same step whether a gene goes from 10 to
20 or from 1000 to 2000. It also pulls in long right tails.

**Formula.**

$$y' = \log_b(y + c)$$

where $b$ is the base (2 in genomics, so one unit means one doubling; $e \approx 2.718$
for the natural log), and $c$ a small *pseudocount* added so that $\log(0)$,
which is undefined, is avoided.

**Example.** Counts 0, 7, 15, 31 with $c = 1$ and base 2 become 0, 3, 4, 5:
each step of 1 is one doubling.

**Picture.** ![Log transform](../figures/glossary/log_transform.png)

**In code.**

| Python | R |
|---|---|
| `np.log2(y + 1)` | `log2(y + 1)` |

**Where it appears.** Topics [2](../topics/topic-2-data-structures-and-measurement-scales.md), [3](../topics/topic-3-exploratory-data-analysis.md), [20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `02`, `03`, `20`.
