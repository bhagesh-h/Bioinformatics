# Pseudoreplication

**In words.** Treating measurements that are not independent (cells from one
mouse, technical repeats) as if each were a separate unit. It makes $n$ look
larger than it is, so p-values become far too small.

**Formula.** The effective number of independent observations is

$$n_{\text{eff}} = \frac{n\,m}{1 + (m-1)\rho}$$

where $n m$ is the number of rows, $m$ the measurements per unit and $\rho$
the [intraclass correlation](intraclass-correlation.md).

**Example.** 4 mice × 200 cells = 800 rows. With $\rho = 0.2$:
$n_{\text{eff}} = 800 / (1 + 199 \times 0.2) = 800/40.8 \approx 20$, not 800.

**Picture.** ![Pseudoreplication](../figures/glossary/pseudoreplication.png)

**Where it appears.** [Topic 1](../topics/topic-1-statistical-thinking-for-biological-experiments.md)eqs. (1.5), (1.8); modules `F4`, `01`, `21`.

---

# 2. Describing data

Once you have values, the first job is to summarise them: where they sit, how
spread out they are, and what shape they make. These summaries are the raw
material for everything after.
