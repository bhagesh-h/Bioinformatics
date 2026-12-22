# Topic 46: Model interpretation and pretrained models

**Notebook:** `46` [Python](../../statsPy/notebooks/bioinformatics/46_interpretation_and_foundation_models.ipynb) | [R](../../statsR/notebooks/bioinformatics/46_interpretation_and_foundation_models.Rmd), step 69 of 70 in the [reading order](../guide/reading-order.md).

## The question

The model predicts well. What is it using, and can you believe the explanation?

## Key equations

**[Permutation](../terms/permutation-test.md) importance.** Break the association between feature $j$ and the
outcome by shuffling it, and measure the loss increase:

$$\text{PI}_j = \mathbb{E}\big[L(y, \hat f(x^{(j\text{-perm})}))\big] - \mathbb{E}\big[L(y, \hat f(x))\big]. \tag{46.1}$$

where $\hat f$ is the fitted model, $L$ the loss (31.1), $x$ the test features,
and $x^{(j\text{-perm})}$ the same features with column $j$ randomly shuffled
across samples.

![Permutation importance with correlated features](../figures/topics/t46_importance.png)

*Adding a near-copy of $x_1$ splits its importance between the two copies, although the information is the same.*

**Shapley values.** Distribute the prediction across features by averaging each
feature's marginal contribution over all orderings:

$$\phi_j = \sum_{S \subseteq F \setminus \{j\}}
  \frac{|S|!\,(|F|-|S|-1)!}{|F|!}\,\big[v(S \cup \{j\}) - v(S)\big], \tag{46.2}$$

with the additivity property

$$\hat f(x) = \phi_0 + \sum_{j} \phi_j. \tag{46.3}$$

where $F$ is the set of all features, $S$ a subset not containing $j$, $|S|$
its size, $v(S)$ the model's average prediction when only the features in $S$
are known (the others averaged over), $v(S \cup \{j\}) - v(S)$ the change when
feature $j$ is revealed, $\phi_j$ (phi) the Shapley value of feature $j$, and
$\phi_0 = v(\emptyset)$ the average prediction. The factorial fraction is the
share of all feature orderings in which exactly the features of $S$ come
before $j$.

**Where both fail.** With correlated features, (46.1) evaluates the model at
input combinations that never occur, so the importance reported is the
behaviour of the model off the data manifold rather than on it. Correlated
features also **split** their credit: two copies of the same informative
variable each look half as important as either alone, and a genuinely important
feature can therefore appear unimportant. This is the same instability that
makes [lasso](../terms/lasso-and-ridge-regression.md) selection arbitrary under collinearity (Topic 31).

An explanation is a statement about the **model**, not about biology. A feature
can be important to a model because it proxies batch.

**Evaluation of pretrained models.** When a model has been pretrained on a
large public corpus, the usual train/test split no longer bounds optimism,
because your test set may be inside the pretraining data. The relevant checks
are: whether your evaluation samples appear in the pretraining corpus; whether
the reported gain survives against a simple baseline on the same splits; and
whether the [embedding](../terms/embedding.md) separates batch rather than biology. Report the baseline.
A large model that does not beat a [linear model](../terms/linear-regression.md) on [pseudobulk](../terms/pseudobulk.md) has not been
shown to be useful.

## Decision rules

1. Report importance with a stated method and its assumptions; they disagree.
2. Under correlated features, interpret groups rather than individual features.
3. An explanation describes the model. Validate the claim experimentally before
   calling it biology.
4. For pretrained models, state the pretraining corpus and check for overlap
   with the evaluation data. Always report a simple baseline.

## Why this topic matters

**The decision it supports:** Judge explanations and foundation models fairly.

**What goes wrong without it:** Over-trusting importance scores.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 45: Longitudinal and time-varying causal inference](topic-45-longitudinal-and-time-varying-causal-inference.md) | Next: [Appendix A: Distribution reference sheet](appendix-a-distribution-reference-sheet.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
