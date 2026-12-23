# k-means and silhouette

**In words.** k-means splits samples into $k$ groups so that each sample is
close to its group's average; the silhouette scores how well a sample fits its
own group compared with the nearest other group.

**Formula.**

$$\min \sum_{c=1}^{k}\sum_{i \in c}\|x_i - \bar x_c\|^2,\qquad s_i = \frac{b_i - a_i}{\max(a_i, b_i)}$$

where $\bar x_c$ is the mean of cluster $c$, $a_i$ the mean distance from
sample $i$ to its own cluster and $b_i$ to the nearest other cluster; $s_i$
lies between $-1$ and 1.

**Example.** $a_i = 1$, $b_i = 4$ gives $s_i = 0.75$: a well-placed sample.

**Where it appears.** [Topic 18](../topics/topic-18-distances-clustering-and-embeddings.md) eq. (18.8)-(18.9); modules `18`, `22`.
