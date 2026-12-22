# Delta-delta Ct

**In words.** The standard qPCR calculation: subtract a reference gene's
cycle number from the target's in each sample ($\Delta C_t$), then compare
groups ($\Delta\Delta C_t$). Lower $C_t$ means more template.

**Formula.** fold change $= 2^{-\Delta\Delta C_t}$, which assumes perfect
doubling; with efficiency $E$ (from a standard curve, $E = 10^{-1/\text{slope}} - 1$)
each cycle is worth a factor $1 + E$.

**Where it appears.** [Topic 49](../topics/topic-49-curves-qpcr-and-derived-quantities.md); module `49`.
