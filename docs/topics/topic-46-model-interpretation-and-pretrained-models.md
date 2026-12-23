# Topic 46: Model interpretation and pretrained models

**Notebook:** `46` [Python](../../statsPy/notebooks/bioinformatics/46_interpretation_and_foundation_models.ipynb) | [R](../../statsR/notebooks/bioinformatics/46_interpretation_and_foundation_models.Rmd), step 73 of 74 in the [reading order](../guide/reading-order.md).

## The question

The model predicts well. What is it using, and can you believe the explanation?

A real case: a network that found pneumonia in X-ray pictures could also tell, almost without an
error, which hospital a picture came from. Pneumonia was much more common in one hospital. In a new
hospital the network was clearly worse.[^zech]

## Key equations

**[Permutation](../terms/permutation-test.md) importance.** Break the association between feature $j$ and the
outcome by shuffling it, and measure the loss increase:

$$\text{PI}_j = \mathbb{E}\big[L(y, \hat f(x^{(j\text{-perm})}))\big] - \mathbb{E}\big[L(y, \hat f(x))\big]. \tag{46.1}$$

where $\hat f$ is the fitted model, $L$ the loss (31.1), $x$ the test features,
and $x^{(j\text{-perm})}$ the same features with column $j$ randomly shuffled
across samples. Use samples that the model has not seen: with the training data, useless features
look useful, because the model has learned their noise. To see how large the importance gets by
chance, shuffle the outcome, train again, and compare.[^altmann]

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
before $j$. For models made of trees there is a fast exact algorithm.[^shap]

**Where both fail.** With correlated features, (46.1) evaluates the model at
input combinations that never occur, so the importance reported is the
behaviour of the model off the data manifold rather than on it. For [random forests](../terms/random-forest.md), a conditional
version that shuffles only among similar samples was proposed.[^strobl] Correlated
features also **split** their credit: two copies of the same informative
variable each look less important than either alone, and a genuinely important
feature can therefore appear unimportant. Shuffle such features together, as one group. This is the same instability that
makes [lasso](../terms/lasso-and-ridge-regression.md) selection arbitrary under collinearity (Topic 31).

An explanation is a statement about the **model**, not about biology. A feature
can be important to a model because it proxies batch. For important decisions, a simple model that
people can read may be the better choice from the start.[^rudin]

**Evaluation of pretrained models.** When a model has been pretrained on a
large public corpus (for example scGPT, with more than 33 million cells[^scgpt]), the usual train/test split no longer bounds optimism,
because your test set may be inside the pretraining data. The relevant checks
are: whether your evaluation samples appear in the pretraining corpus (a data leak, a common error in
many fields[^leak]); whether
the reported gain survives against a simple baseline on the same splits; and
whether the [embedding](../terms/embedding.md) separates batch rather than biology. Report the baseline.
A large model that does not beat a [linear model](../terms/linear-regression.md) on [pseudobulk](../terms/pseudobulk.md) has not been
shown to be useful. This is a real concern: for the effect of switching genes off, none of five
foundation models beat very simple baselines,[^ahlmann] and without further training scGPT and
Geneformer were sometimes worse than simpler methods.[^zeroshot] A broader comparison of six models
found them useful for many tasks, but none best everywhere.[^wu]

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

## Sources

[^zech]: Zech JR, et al. (2018). Variable generalization performance of a deep learning model to detect pneumonia in chest radiographs: a cross-sectional study. *PLoS Medicine* 15(11):e1002683. [doi](https://doi.org/10.1371/journal.pmed.1002683)
[^altmann]: Altmann A, Tolosi L, Sander O, Lengauer T (2010). Permutation importance: a corrected feature importance measure. *Bioinformatics* 26(10):1340-1347. [doi](https://doi.org/10.1093/bioinformatics/btq134)
[^shap]: Lundberg SM, et al. (2020). From local explanations to global understanding with explainable AI for trees. *Nature Machine Intelligence* 2(1):56-67. [doi](https://doi.org/10.1038/s42256-019-0138-9)
[^strobl]: Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. *BMC Bioinformatics* 9:307. [doi](https://doi.org/10.1186/1471-2105-9-307)
[^rudin]: Rudin C (2019). Stop explaining black box machine learning models for high stakes decisions and use interpretable models instead. *Nature Machine Intelligence* 1(5):206-215. [doi](https://doi.org/10.1038/s42256-019-0048-x)
[^scgpt]: Cui H, et al. (2024). scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nature Methods* 21(8):1470-1480. [doi](https://doi.org/10.1038/s41592-024-02201-0)
[^leak]: Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
[^ahlmann]: Ahlmann-Eltze C, Huber W, Anders S (2025). Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nature Methods* 22(8):1657-1661. [doi](https://doi.org/10.1038/s41592-025-02772-6)
[^zeroshot]: Kedzierska KZ, Crawford L, Amini AP, Lu AX (2025). Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biology* 26:101. [doi](https://doi.org/10.1186/s13059-025-03574-x)
[^wu]: Wu J, et al. (2025). Biology-driven insights into the power of single-cell foundation models. *Genome Biology* 26:334. [doi](https://doi.org/10.1186/s13059-025-03781-6)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 45: Longitudinal and time-varying causal inference](topic-45-longitudinal-and-time-varying-causal-inference.md) | Next: [Appendix A: Distribution reference sheet](appendix-a-distribution-reference-sheet.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
