# Fold change and log fold change

**In words.** How many times larger one value is than another. Genomics
usually reports its base-2 logarithm, the *log fold change*: +1 means doubled,
-1 means halved, 0 means unchanged.

**Formula.**

$$\mathrm{FC} = \frac{\mu_B}{\mu_A},\qquad \mathrm{LFC} = \log_2 \mathrm{FC} = \log_2 \mu_B - \log_2 \mu_A$$

where $\mu_A$ and $\mu_B$ are the average expression in conditions A and B.

**Example.** 50 reads in controls, 200 in treated: FC $= 4$, LFC $= 2$.

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `20`, `C2`.
