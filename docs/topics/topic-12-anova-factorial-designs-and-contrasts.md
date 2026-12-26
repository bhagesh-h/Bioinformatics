# Topic 12: ANOVA, factorial designs, and contrasts

**Notebook:** `12` [Python](../../statsPy/notebooks/core/12_anova_and_contrasts.ipynb) | [R](../../statsR/notebooks/core/12_anova_and_contrasts.Rmd), step 21 of 74 in the [reading order](../guide/reading-order.md).

## The question

With three or more groups, which comparisons actually encode the biology? The
omnibus "are they all equal?" is rarely the scientific question.

## Key equations

**The sum-of-squares decomposition.** With $k$ groups, $n_j$ per group,
$N = \sum n_j$:

$$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}}
= \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}. \tag{12.1}$$

This is Pythagoras in $\mathbb{R}^N$: the two right-hand terms are orthogonal
projections. The omnibus test is their ratio of mean squares:

$$F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}
\ \sim\ F_{k-1,\,N-k}. \tag{12.2}$$

For $k=2$, $F = t^2$ exactly - [ANOVA](../terms/anova.md) is the [linear model](../terms/linear-regression.md) of (7.5) again.

**[Contrasts](../terms/contrast.md)** are where the science lives. A contrast is a weighted combination
of group means with weights summing to zero:

$$L = \sum_{j=1}^{k} c_j \mu_j, \quad \sum_j c_j = 0; \qquad
\hat{L} = \sum_j c_j \bar{y}_j, \quad
\widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}. \tag{12.3}$$

where $k$ is the number of groups, $\mu_j$ and $\bar y_j$ the true and sample
mean of group $j$, $n_j$ its size, $c_j$ the contrast weights, $\hat\sigma^2$ the
residual variance and $N$ the total sample size. Example: $c = (1, -1/2, -1/2)$
compares group 1 with the average of groups 2 and 3.

![Contrasts](../figures/topics/t12_contrasts.png)

*One experiment, three questions: each contrast is a set of weights on the four group means, with its own estimate and interval. The trend contrast uses all groups at once.*

Then $t = \hat L/\widehat{\operatorname{SE}}(\hat L) \sim t_{N-k}$. The
zero-sum requirement is what makes $L$ invariant to the grand mean, so it
estimates a *difference* rather than a level.

Useful contrast vectors for $k=4$ ordered dose groups
$(0, 1, 2, 3)$:

| Purpose | $\mathbf{c}$ |
|---|---|
| Treated vs control | $(-1, 1/3, 1/3, 1/3)$ |
| Highest vs lowest | $(-1, 0, 0, 1)$ |
| Linear trend | $(-3, -1, 1, 3)$ |
| Quadratic trend | $(1, -1, -1, 1)$ |

Two contrasts are **orthogonal** when $\sum_j c_j d_j / n_j = 0$; orthogonal
contrasts partition $\mathrm{SS}_{\text{between}}$ into independent pieces and
their tests are uncorrelated.

**Coding schemes determine what the intercept means.**

- *Treatment (dummy) coding*, R's default: $\beta_0 = \mu_{\text{reference}}$
  and $\beta_j = \mu_j - \mu_{\text{reference}}$.
- *Sum-to-zero coding*: $\beta_0 = \bar\mu$ (unweighted grand mean) and
  $\beta_j = \mu_j - \bar\mu$. Required for Type III SS to be interpretable.
- *Helmert*: each level vs the mean of preceding levels.

The fitted values are identical under all codings; only the parameter meanings
change. Reporting "the effect of treatment" without stating the coding is
ambiguous.

**Factorial designs and [interaction](../terms/interaction.md).** For factors $A$ (levels $a$) and $B$
(levels $b$):

$$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}. \tag{12.4}$$

The interaction is a *difference of differences*:

$$(\alpha\beta)_{ij} \ \text{captures} \
\big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big). \tag{12.5}$$

where $\mu_{ij}$ is the mean at level $i$ of $A$ and level $j$ of $B$: the
interaction is how much the effect of $B$ changes between the levels of $A$.

![Interaction](../figures/glossary/interaction.png)

*Left: parallel lines, the drug adds the same amount in both [genotypes](../terms/genotype.md). Right: the lines are not parallel, the effect of the drug depends on genotype; that difference of differences is the interaction.*

**When an interaction is present, a "main effect" is an average over the levels
of the other factor**, which may correspond to no real condition. Report
simple (conditional) effects instead.

**An interaction is defined on a scale.** [Genetic interaction screens](../terms/genetic-interaction-score.md)
compare a double mutant's growth $W_{ab}$ with the product of the single
mutants' growth, $\varepsilon_{ab} = W_{ab} - W_a W_b$; on the log scale this
multiplicative reference becomes additive, and the interaction is the
$(\alpha\beta)$ term of a model for $\log W$. The same data give a different
score under an additive reference ($W_a + W_b - 1$), so state the scale
before comparing interaction scores.

The efficiency argument for factorials: in a $2\times2$ design with $N$ units,
every unit is used for *both* main effects. The main effect of $A$ compares the
$N/2$ units at each level of $A$, so

$$\operatorname{Var}\big(\hat\alpha_{\text{factorial}}\big) = \sigma^2\Big(\frac{1}{N/2} + \frac{1}{N/2}\Big) = \frac{4\sigma^2}{N}, \qquad
\operatorname{Var}\big(\hat\alpha_{\text{separate}}\big) = \sigma^2\Big(\frac{1}{N/4} + \frac{1}{N/4}\Big) = \frac{8\sigma^2}{N} \tag{12.5a}$$

where $\hat\alpha$ is the estimated main effect of $A$ (assuming no
interaction) and "separate" means spending the same $N$ units on two
one-factor experiments of $N/2$ each. The factorial halves the [variance](../terms/variance.md), which
is the same as doubling the sample size, and gets the interaction for free.

**Types of sums of squares.** The sum of squares of a term is the drop in
[residual](../terms/residual.md) sum of squares when that term is added to a model:

$$\mathrm{SS}(B \mid A) = \mathrm{RSS}(y \sim A) - \mathrm{RSS}(y \sim A + B) \tag{12.5b}$$

where $\mathrm{RSS}(y \sim A)$ is the residual sum of squares of the model with
$A$ only. The three "types" differ only in which terms are already in the model
before the term is added. For unbalanced designs the order of terms matters:

- **Type I (sequential):** $\mathrm{SS}(A)$, then $\mathrm{SS}(B\mid A)$, then
  $\mathrm{SS}(AB \mid A,B)$. Depends on order. Appropriate when there is a
  genuine hierarchy (e.g. block before treatment).
- **Type II:** each main effect adjusted for the other main effects but not
  interactions. Most powerful when interactions are absent.
- **Type III:** each term adjusted for all others including interactions.
  Requires sum-to-zero contrasts to be meaningful; with treatment coding it
  tests hypotheses nobody wants.

The honest framing: stop arguing about SS types and instead write down the two
models you want to compare with (11.6), plus the contrasts you care about.

**[Effect sizes](../terms/effect-size.md).** $\eta^2 = \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$
is [biased](../terms/bias.md) upward; $\omega^2$ corrects it:

$$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}}
{\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}. \tag{12.6}$$

**Post-hoc multiplicity.** Tukey's HSD controls [FWER](../terms/family-wise-error-rate.md) across all $\binom{k}{2}$
pairwise comparisons using the studentised range distribution $q_{k,N-k}$:

$$\bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\,
\hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}. \tag{12.7}$$

Dunnett's test is more powerful when all comparisons are against a single
control. For a handful of pre-specified contrasts, Holm (8.4) is simplest and
valid.

**"Significant in one group, not in the other."** To compare an effect
between two independent subgroups,

$$z = \frac{\hat\beta_1 - \hat\beta_2}{\sqrt{\text{SE}_1^2 + \text{SE}_2^2}}. \tag{12.8}$$

where $\hat\beta_g$ is the effect estimated within subgroup $g$ with standard
error $\text{SE}_g$; in a single model this is the test of the interaction.
A significant effect in one subgroup and a non-significant one in the other
is not evidence that the effects differ (Gelman and Stern 2006).

## Decision rules

1. Pre-specify contrasts. An omnibus F followed by all-pairs testing is rarely
   the best use of the data.
2. Check the interaction before interpreting main effects.
3. For ordered doses, a trend contrast has far more [power](../terms/power.md) than all-pairs tests.
4. Balance your design when you can; it makes contrasts orthogonal and makes the
   SS-type question disappear.

## Why this topic matters

Learn ANOVA as linear modelling of categorical predictors rather than as a separate family of procedures. Emphasize contrasts, interactions, imbalance, and scientifically targeted comparisons.

### What it covers

- One-way and multi-way ANOVA.
- Omnibus tests versus targeted contrasts.
- Treatment, sum-to-zero, Helmert, and custom contrast coding.
- Main effects in the presence of interactions.
- Balanced and unbalanced designs.
- Type I, II, and III sums of squares and why model questions matter more than labels.
- Repeated-measures ANOVA versus [mixed models](../terms/mixed-model.md).
- Post-hoc comparisons and multiplicity.
- Trend contrasts for ordered doses.
- Factorial perturbation and genotype-by-environment designs.

### Data to practise on

- Three or more treatment groups.
- Dose-response experiments.
- Genotype-by-treatment experiments.
- Tissue-by-condition expression studies.

### What you should be able to decide

- Decide whether an omnibus hypothesis is useful or a pre-specified contrast is preferable.
- Interpret main effects only after checking interactions.
- Avoid automatic all-pairs testing when only a few biological comparisons matter.

## Sources

- Collins LM, Dziak JJ, Li R (2009). Design of experiments with multiple independent variables: a resource management perspective on complete and reduced factorial designs. *Psychological Methods* 14(3):202-224. [doi](https://doi.org/10.1037/a0015826)
- Gelman A, Stern H (2006). The difference between "significant" and "not significant" is not itself statistically significant. *The American Statistician* 60(4):328-331. [doi](https://doi.org/10.1198/000313006X152649)
- Guenole A, et al. (2013). Dissection of DNA damage responses using multiconditional genetic interaction maps. *Molecular Cell* 49(2):346-358. [doi](https://doi.org/10.1016/j.molcel.2012.11.023)
- Ho J, Tumkaya T, Aryal S, Choi H, Claridge-Chang A (2019). Moving beyond P values: data analysis with estimation graphics. *Nature Methods* 16(7):565-566. [doi](https://doi.org/10.1038/s41592-019-0470-3)
- Lakens D (2013). Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. *Frontiers in Psychology* 4:863. [doi](https://doi.org/10.3389/fpsyg.2013.00863)
- Mani R, St Onge RP, Hartman JL, Giaever G, Roth FP (2008). Defining genetic interaction. *PNAS* 105(9):3461-3466. [doi](https://doi.org/10.1073/pnas.0712255105)
- Nieuwenhuis S, Forstmann BU, Wagenmakers EJ (2011). Erroneous analyses of interactions in neuroscience: a problem of significance. *Nature Neuroscience* 14(9):1105-1107. [doi](https://doi.org/10.1038/nn.2886)
- Schad DJ, Vasishth S, Hohenstein S, Kliegl R (2020). How to capitalize on a priori contrasts in linear (mixed) models: a tutorial. *Journal of Memory and Language* 110:104038. [doi](https://doi.org/10.1016/j.jml.2019.104038)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 11: Linear regression as the core framework](topic-11-linear-regression-as-the-core-framework.md) | Next: [Topic 13: Generalised linear models](topic-13-generalised-linear-models.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
