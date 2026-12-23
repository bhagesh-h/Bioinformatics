# False discovery rate

**In words.** The expected *fraction* of your discoveries that are false. It
is the natural error rate for screens where you will follow up a list, not
bet everything on one result.

**Formula.**

$$\mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R, 1)}\right]$$

where $V$ is the number of false discoveries, $R$ the total number of
discoveries, and $\max(R, 1)$ avoids dividing by zero when nothing is found.

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md) eq. (8.2); modules `08`, `36`.
