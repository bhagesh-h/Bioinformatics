# 0.2 Variables: the things you measure

**Notebook:** `F1` [Python](../../statsPy/notebooks/foundations/F1_variables_populations_samples.ipynb) | [R](../../statsR/notebooks/foundations/F1_variables_populations_samples.Rmd), step 1 of 70 in the [reading order](../guide/reading-order.md).

A **[variable](../terms/variable.md)** is anything you record that can differ
between the things you measure. Weight is a variable. Treatment group is a
variable. So is the count of reads mapping to a gene.

A **[unit](../terms/unit.md)** (or *observation*, or *case*) is the thing
being measured: a mouse, a patient, a cell, a tumour [sample](../terms/sample.md). Deciding what your
unit is turns out to be the most consequential decision in experimental
biology, and Topic 1 is devoted to it.

Data is usually laid out with one row per unit and one column per variable:

| mouse | treatment | weight_g | marker | [genotype](../terms/genotype.md) |
|---|---|---|---|---|
| m1 | control | 24.1 | 12.6 | wild-type |
| m2 | control | 22.8 | 11.9 | wild-type |
| m3 | drug | 23.5 | 10.2 | mutant |

To talk about a column in general, give the variable a capital letter and its
value in row $i$ a lower-case letter with that index. The weights above are
$y_1 = 24.1$, $y_2 = 22.8$, $y_3 = 23.5$, and $n = 3$ is the number of units.

## The first summary: the mean

The simplest thing to do with a column of numbers is average it. The **sample
[mean](../terms/mean.md)** is

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i \tag{0.1}$$

where $y_i$ is the value for unit $i$, $n$ is the number of units, and
$\sum_{i=1}^{n}$ (a capital Greek "sigma") means "add up what follows for
$i = 1, 2, \dots, n$". The bar over the $y$ is read "y-bar" and always means
*the average of the $y$ values*.

For the three weights: $\bar{y} = (24.1 + 22.8 + 23.5)/3 = 70.4/3 = 23.47$ g.

The mean is the balance point of the data. It is pulled towards extreme values,
which is why the [median](../terms/median.md) (the middle value once the data
are sorted) is sometimes the better summary:

![Mean and median](../figures/glossary/mean_median.png)

## The types of variable, and why the type matters

The type determines which arithmetic is *meaningful*, which determines which
methods are valid. This is not pedantry: it is the source of a large fraction
of real analysis errors. Each type below is given as the set of values it can
take, because that set is what rules methods in or out.

![The types of variable](../figures/stats/variable_types.png)

**[Continuous](../terms/continuous-variable.md)**: any value in a range, and
differences are meaningful. Weight, concentration, temperature,
log-expression. Formally $y_i \in \mathbb{R}$, the real numbers (or an
interval of them). You can average it.

**[Count](../terms/count-variable.md)**: a whole number of things: reads,
colonies, cells, [events](../terms/event.md). Formally $y_i \in \{0, 1, 2, \dots\}$. Counts are
never negative, and their *spread grows with their size*: a gene averaging
10,000 reads varies by hundreds, one averaging 10 reads varies by two or three.
(§0.4 turns "spread" into a number, the [variance](../terms/variance.md), and §0.5 gives the formula
for exactly how it grows.) This is why RNA-seq cannot be analysed with methods
designed for continuous data, and it is the whole subject of Topics 13 and 20.

**[Binary](../terms/binary-variable.md)**: exactly two possible values:
responded or not, alive or dead, mutated or wild-type. Coded
$y_i \in \{0, 1\}$, which makes the mean the *proportion* of 1s, a fact used
constantly:

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i = \frac{\#\{i : y_i = 1\}}{n} \tag{0.2}$$

where $\#\{i : y_i = 1\}$ means "the number of units whose value is 1". Five
patients with responses 1, 0, 1, 1, 0 have $\bar{y} = 3/5 = 0.6$: 60% responded.

**[Categorical](../terms/categorical-variable.md)** (nominal): several
unordered labels: cell type, treatment arm, sequencing centre. Formally
$y_i \in \{c_1, \dots, c_K\}$ for $K$ labels. There is no meaningful average of
"B cell" and "T cell". Software must be told these are labels, not numbers;
forgetting is a classic error, and one that produces no warning.

**[Ordinal](../terms/ordinal-variable.md)**: ordered labels with no fixed
spacing: tumour grade I < II < III, "mild < moderate < severe". Grade III is
worse than grade II, but it is not "one unit" worse in any defensible sense.
Treating ordinal data as continuous is sometimes defensible and always a
decision you should make consciously.

**[Proportion or compositional](../terms/compositional-data.md)**: parts of a
whole: cell-type fractions, microbiome relative abundances. If part $k$ has
true amount $c_k$, what you observe is its share of the total,

$$p_k = \frac{c_k}{\sum_{j=1}^{D} c_j},\qquad p_1 + p_2 + \dots + p_D = 1 \tag{0.3}$$

where $D$ is the number of parts. Because the shares must add to 1, if one
component goes up the others *must* go down, whether or not anything happened
to them. Two cell types at 100 cells each are 50%/50%; double the first to 200
and the second becomes 33%, although it never changed:

![Compositional closure](../figures/glossary/compositional.png)

Topics 22 and 26 exist because of this.

**Time-to-event (censored)**: how long until something happens, where for some
units it has not happened yet when the study ends. You know patient 7 survived
*at least* 400 days, not how long they will survive. Each unit contributes an
observed time $t_i$ and an indicator $\delta_i$ (1 if the event was seen, 0 if
the unit was [censored](../terms/censoring.md)). That partial information is
precious and discarding it is a serious error. This is Topic 28.

> **Why this matters immediately.** Nearly every "which test should I use?"
> question is answered by naming the variable type of the [outcome](../terms/outcome.md) and the
> structure of the design. Get the type right and the method usually follows.

<!-- BEGIN crossref:nav -->
---

Previous: [0.1 What statistics is actually for](basics-01-what-statistics-is-actually-for.md) | Next: [0.3 Populations and samples](basics-03-populations-and-samples.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
