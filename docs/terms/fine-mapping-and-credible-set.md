# Fine-mapping and credible set

**In words.** Deciding which variant in a GWAS locus is causal. Each variant
gets a posterior inclusion probability (PIP); the credible set is the smallest
group of variants that contains the causal one with 95% probability.

**Formula.** Under one causal variant,

$$\mathrm{PIP}_j = \frac{\mathrm{ABF}_j}{\sum_k \mathrm{ABF}_k},\qquad \text{credible set: smallest } \mathcal C \text{ with } \sum_{j\in\mathcal C}\mathrm{PIP}_j \ge 0.95$$

where $\mathrm{ABF}_j$ is the approximate Bayes factor of variant $j$
(eq. (43.1)).

**Example.** PIPs 0.5, 0.3, 0.1, 0.05, 0.05 give a credible set of 4 variants.

**Where it appears.** [Topic 43](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) eq. (43.1)-(43.3); module `43`.
