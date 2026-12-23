# Benjamini-Hochberg

**In words.** The standard procedure for controlling the FDR: sort the
p-values, and reject all of them up to the largest one that falls under a
sloping line.

**Formula.** Sort $p_{(1)} \le \dots \le p_{(G)}$ and find

$$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\}$$

then reject the $k$ smallest. This controls $\mathrm{FDR} \le \alpha$ for
independent or positively dependent tests.

**Picture.** ![Benjamini-Hochberg](../figures/glossary/bh.png)

**In code.**

| Python | R |
|---|---|
| `multipletests(p, method="fdr_bh")` (statsmodels) | `p.adjust(p, "BH")` |

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md) eq. (8.5); modules `08`, `36`.
