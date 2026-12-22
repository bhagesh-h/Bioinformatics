# Offset

**In words.** A known quantity entered into a count model with its
coefficient fixed at 1, so the model describes a *rate*. Library size is the
classic offset in RNA-seq.

**Formula.** $\log\mathbb{E}[Y_i] = \log N_i + \beta_0 + \beta_1 x_i$, so
$\mathbb{E}[Y_i]/N_i = e^{\beta_0 + \beta_1 x_i}$, where $N_i$ is sample $i$'s
exposure (for example its [library size](library-size.md)).

**Where it appears.** Topics [13](../topics/topic-13-generalised-linear-models.md), [20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `13`, `20`.
