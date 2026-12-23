# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Applied 46: What does the model use?
#
# **Curriculum link:** Topic 46, equations (46.1)-(46.3)
# ([Topic 46](../../../docs/topics/topic-46-model-interpretation-and-pretrained-models.md))
# **Core modules used:** 11 (similar predictors), 19 (batches), 31 (prediction), 52 (trees).
#
# **Reading order:** step 73 of 74, about 75 minutes.
# **Next:** [Case study C5 Real data, real problems](../case_studies/C5_messy_real_data.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 31 asked: how well does a model predict new patients? Now the model predicts well, and the next question comes at once: *what does it use?*
#
# **A real case.** Zech et al. (2018) trained a network to find pneumonia in 158,000 X-ray pictures from three hospitals. In pictures from the hospitals of the training it worked very well. In a new hospital it was clearly worse. The network could tell from the picture, almost without an error, which *hospital* it came from. In one hospital 34% of the patients had pneumonia, in another 1%. So the name of the hospital alone was already a good "diagnosis".
#
# This is the main idea of this module: **an explanation tells us about the model, not about biology.**

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | importance by shuffling, eq. (46.1) | a function that takes any model |
# | twins share the importance | shuffling two columns together |
# | old data make useless genes look important | training data and test data |
# | Shapley values, eqs. (46.2)-(46.3) | going through all subsets |
# | a model that recognises the hospital | testing in a new hospital |
# | large pretrained models | simple baselines |


# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import itertools                         # itertools: all subsets
import math                              # math: factorials

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
import statsmodels.api as sm             # statsmodels: logistic regression
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, prediction    # course library

course.setup("46_interpretation_and_foundation_models")
rng = np.random.default_rng(46)

# %% [markdown]
# ## 1. Shuffle one gene
#
# How important is a gene for a model? Take the test data. Shuffle this one gene between the patients, so that its values are real but belong to the wrong people. If the predictions get much worse, the model needed the gene. This is **[permutation](../../../docs/terms/permutation-test.md) importance** (eq. (46.1)):
#
# $$\text{PI}_j = \text{error after shuffling gene } j \;-\; \text{error before}$$
#
# It works for every model, because we only need its predictions. We predict a drug response from five genes. The true cause is the activity of a pathway, which we do not see. Genes 1 and 2 are **twins**: both follow this pathway. Genes 3 and 4 have an effect of their own, and gene 5 has none.

# %%
def patients(n):
    pathway = rng.normal(size=n)
    genes = rng.normal(size=(n, 5))
    genes[:, :2] = pathway[:, None] + 0.3 * genes[:, :2]                                # the twins
    return genes, 2 * pathway + genes[:, 2] + 0.5 * genes[:, 3] + rng.normal(size=n)

def linear_model(X, y):
    """Returns a function that predicts."""
    b = np.linalg.lstsq(np.column_stack([np.ones(len(X)), X]), y, rcond=None)[0]
    return lambda new: b[0] + new @ b[1:]

def squared_error(y, predicted):
    return np.mean((y - predicted) ** 2)

def importance(model, X, y, columns, error=squared_error, repeats=20):
    """Error after shuffling the columns (together) minus error before."""
    after = []
    for _ in range(repeats):
        shuffled = X.copy()
        shuffled[:, columns] = X[rng.permutation(len(X))][:, columns]
        after.append(error(y, model(shuffled)))
    return np.mean(after) - error(y, model(X))

X, y = patients(500)
X_new, y_new = patients(500)
one_twin = [0, 2, 3, 4]
small, full = linear_model(X[:, one_twin], y), linear_model(X, y)
left = {f"gene {g + 1}": importance(small, X_new[:, one_twin], y_new, [k]) for k, g in enumerate(one_twin)}
right = {f"gene {g + 1}": importance(full, X_new, y_new, [g]) for g in range(5)} | {"1 and 2\ntogether": importance(full, X_new, y_new, [0, 1])}

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8), sharey=True)
for ax, values, title in [(axes[0], left, "model without gene 2"), (axes[1], right, "model with both twins")]:
    ax.bar(list(values), list(values.values()), color=[plots.PALETTE["orange" if name[0] in "12" or name[-1] in "12" else "blue"] for name in values])
    ax.set_title(title)
axes[0].set_ylabel("importance")
course.show(fig, "twins")
print(f"error of the model without gene 2: {squared_error(y_new, small(X_new[:, one_twin])):.2f}, with both twins: {squared_error(y_new, full(X_new)):.2f}")

# %% [markdown]
# **What you see.** On the left, gene 1 is by far the most important. On the right the model is a little better, but gene 1 has lost most of its importance. It shares the work with its twin. If one is shuffled, the other still knows the pathway. Only when we shuffle both *together* do we see how important the pathway is.
#
# So "gene 1 is not important" can mean "gene 1 has a twin". Look at groups of similar genes, not at single genes.
#
# There is a second problem. Shuffling makes patients who cannot exist: gene 1 high and its twin low. The model never saw such a patient, and its answer there says little. Strobl et al. (2008) found that this can also make groups of similar genes look *too* important in [random forests](../../../docs/terms/random-forest.md), and proposed to shuffle only among similar patients.
#
# ### Example 1: Importance by hand
#
# **Goal.** The error is 1.0. After shuffling a gene it is 1.1, 1.3 and 1.2 in three tries. How important is the gene?

# %%
print(f"{np.mean([1.1, 1.3, 1.2]) - 1.0:.1f}")

# %% [markdown]
# **What you see.** 0.2, in the unit of the error. So always say which error and which data you used.
#
# ### "The most important gene was ..."
#
# Which of the twins wins? We repeat the study 500 times with 100 patients.

# %%
winners = np.zeros(500, dtype=int)
for study in range(500):
    X_a, y_a = patients(100)
    X_b, y_b = patients(100)
    model = linear_model(X_a, y_a)
    winners[study] = np.argmax([importance(model, X_b, y_b, [g], repeats=5) for g in range(5)])
print(", ".join(f"gene {g + 1}: {np.mean(winners == g):.0%}" for g in range(5)))

# %% [markdown]
# **What you see.** Gene 1 wins in about 40% of the studies, gene 2 in about 40%, and gene 3 in the rest. One team publishes gene 1, another team gene 2, and each cannot confirm the result of the other. Nobody made a mistake. So report how often a gene is on top if you repeat the analysis with new samples of the patients (the [bootstrap](../../../docs/terms/bootstrap.md)).

# %% [markdown]
# ## 2. Use new data for the importance
#
# 60 genes, 100 patients, and only genes 1 to 3 have an effect. We compute the importance twice: with the patients of the training, and with new ones.

# %%
def many_genes(n, genes=60):
    X = rng.normal(size=(n, genes))
    return X, X[:, :3].sum(axis=1) + rng.normal(size=n)

X_train, y_train = many_genes(100)
X_test, y_test = many_genes(1000)
model = linear_model(X_train, y_train)
fig, axes = plt.subplots(1, 2, figsize=(13, 3.6), sharey=True)
for ax, name, data in [(axes[0], "patients of the training", (X_train, y_train)), (axes[1], "new patients", (X_test, y_test))]:
    values = np.array([importance(model, *data, [g]) for g in range(60)])
    ax.bar(np.arange(1, 61), values, color=[plots.PALETTE["blue" if g < 3 else "grey"] for g in range(60)])
    ax.set(title=name, xlabel="gene")
    print(f"{name}: average importance of the 57 useless genes {values[3:].mean():.3f}, positive for {np.mean(values[3:] > 0):.0%} of them")
axes[0].set_ylabel("importance")
course.show(fig, "old_and_new_patients")

# %% [markdown]
# **What you see.** With the patients of the training, nearly all useless genes seem to help a little. With new patients their importance is about 0, sometimes a bit above, sometimes a bit below.
#
# **Why.** The model learned the noise of its own patients (Module 31). There the useless genes really help, but only there. Even with new data some gene will be on top by chance. Altmann et al. (2010) give a test: shuffle the *outcome*, train again, and look how large the importance gets when there is nothing to find.

# %% [markdown]
# ## 3. Why did *this* patient get this prediction?
#
# Importance is about all patients. A doctor asks about one. The **Shapley value** comes from game theory: some players win a prize together, how do we share it in a fair way? Here the players are the genes, and the prize is the difference between the prediction for this patient and the average prediction.
#
# We reveal the genes one after the other and note how much the prediction changes. The change depends on the order, so we average over all orders (eq. (46.2)):
#
# $$\phi_j = \sum_{S \subseteq F \setminus \{j\}} \frac{|S|!\,(|F|-|S|-1)!}{|F|!}\,\big[v(S \cup \{j\}) - v(S)\big]$$
#
# where $F$ is the set of all genes, $S$ a group of genes without gene $j$, and $v(S)$ the average prediction if we know only the genes in $S$. The fraction is the part of all orders in which exactly $S$ comes before $j$. The values add up to the prediction (eq. (46.3)):
#
# $$\hat f(x) = \phi_0 + \sum_j \phi_j$$
#
# where $\phi_0$ is the average prediction.

# %%
def shapley(model, patient, others):
    """Shapley value of each gene for one patient; `others` fill in the genes that we do not know."""
    size = len(patient)
    def v(known):
        filled = others.copy()
        filled[:, list(known)] = patient[list(known)]
        return model(filled).mean()
    values = np.zeros(size)
    for j in range(size):
        rest = [g for g in range(size) if g != j]
        for count in range(size):
            for group in itertools.combinations(rest, count):
                share = math.factorial(count) * math.factorial(size - count - 1) / math.factorial(size)
                values[j] += share * (v(group + (j,)) - v(group))
    return v(()), values

def with_teamwork(X):
    return X[:, 0] + X[:, 1] + 2 * X[:, 0] * X[:, 2]                                    # genes 1 and 3 work together, gene 4 is not used

others = rng.normal(size=(2000, 4))
patient = np.array([1.5, -0.5, 1.0, 2.0])
start, values = shapley(with_teamwork, patient, others)

fig, ax = plt.subplots(figsize=(8, 3.2))
edges = start + np.append(0, np.cumsum(values))
ax.barh([f"gene {g + 1} = {patient[g]}" for g in range(4)], values, left=edges[:-1], color=[plots.PALETTE["blue" if value >= 0 else "red"] for value in values])
ax.axvline(start, color="black", ls=":", label="average prediction")
ax.axvline(edges[-1], color="black", label="prediction for this patient")
ax.invert_yaxis()
ax.set_xlabel("prediction")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "one_patient")
print(f"average {start:.2f} + values {values.round(2)} = {edges[-1]:.2f}; prediction {with_teamwork(patient[None, :])[0]:.2f}")

# %% [markdown]
# **What you see.** Start at the average, add the four bars, and you arrive at the prediction. Genes 1 and 3 share the part that they make together. Gene 4 has a high value, but the model does not use it, so it gets (nearly) nothing. Gene 2 pulls the prediction down.
#
# With many genes there are too many orders. Lundberg et al. (2020) found a fast exact way for models made of trees. The weak points stay the same: the method also fills in values that may not fit together, and twins share the credit.
#
# ### Example 2: Shapley values without a computer
#
# **Goal.** A model says: risk = 3 x gene A + 2 x gene B. On average both genes are 1. A patient has A = 2 and B = 1. What are the Shapley values?

# %%
print(f"average {3 * 1 + 2 * 1}, gene A {3 * (2 - 1)}, gene B {2 * (1 - 1)}, prediction {3 * 2 + 2 * 1}")

# %% [markdown]
# **What you see.** Gene A gives +3 and gene B 0, together 5 + 3 = 8. In a model without teamwork the value is the slope times the distance from the average. Gene B matters in the model, but not for *this* patient, who is average.

# %% [markdown]
# ## 4. The model that recognises the hospital
#
# Now we copy the X-ray case with genes. In hospital A 35% of the patients are ill, in hospital B 5%. Genes 1 to 3 have a real but weak link to the disease. Gene 10 has nothing to do with it, but it is higher in hospital A, because the samples are stored in another way.

# %%
def hospital(n, ill, storage):
    y = rng.binomial(1, ill, n)
    X = rng.normal(size=(n, 10))
    X[:, :3] += 0.4 * y[:, None]
    X[:, 9] += storage
    return X, y

def two_hospitals(n):
    (X_a, y_a), (X_b, y_b) = hospital(n, 0.35, 2.5), hospital(n, 0.05, 0)
    return np.vstack([X_a, X_b]), np.append(y_a, y_b), np.repeat(["A", "B"], n)

X, y, _ = two_hospitals(1000)
fitted = sm.Logit(y, sm.add_constant(X)).fit(disp=0)
risk = lambda X: fitted.predict(sm.add_constant(X, has_constant="add"))
log_loss = lambda y, p: -np.mean(y * np.log(p) + (1 - y) * np.log(1 - p))

X_new, y_new, where = two_hospitals(2000)
X_c, y_c = hospital(4000, 0.2, 1.25)                                                    # a third hospital with its own storage
values = [importance(risk, X_new, y_new, [g], log_loss) for g in range(10)]
tests = {"new patients from A and B": prediction.auc(risk(X_new), y_new), "only the name of the hospital": prediction.auc((where == "A").astype(float), y_new),
         "only patients from A": prediction.auc(risk(X_new[where == "A"]), y_new[where == "A"]), "a new hospital C": prediction.auc(risk(X_c), y_c)}
fig, axes = plt.subplots(1, 2, figsize=(14, 3.8))
axes[0].bar(np.arange(1, 11), values, color=[plots.PALETTE["blue" if g < 3 else "red" if g == 9 else "grey"] for g in range(10)])
axes[0].set(xticks=range(1, 11), xlabel="gene", ylabel="importance", title="gene 10 (red) only knows the hospital")
axes[1].barh(list(tests), list(tests.values()), color=[plots.PALETTE[c] for c in ("orange", "red", "blue", "blue")])
axes[1].axvline(0.5, color="black", ls="--")
axes[1].invert_yaxis()
axes[1].set(xlim=(0.4, 1), xlabel="AUC (0.5 = guessing)")
fig.tight_layout()
course.show(fig, "the_hospital")
print(pd.Series(tests).round(2).to_string())

# %% [markdown]
# **What you see.** Gene 10 is the most important gene, although it has nothing to do with the disease. The [AUC](../../../docs/terms/auc.md) of about 0.77 looks good, but the name of the hospital alone gives almost as much (about 0.74). If we look only at patients from hospital A, or at a new hospital, the AUC falls to about 0.65. This is what the real genes 1 to 3 can do.
#
# In the X-ray study it was the same: to sort the pictures by hospital alone gave an AUC of 0.86. The importance did its job here. It showed what the model uses. But a reader without this suspicion would publish gene 10 as a "biomarker". Three checks help:
#
# 1. Can the model, or the top gene, predict the hospital, the batch or the day? Then stop.
# 2. Compute the AUC *inside* each hospital.
# 3. Test in a hospital that was not in the training.
#
# If a decision is important, a simple model that everybody can read is often the better choice. Rudin (2019) argues that explaining a black box afterwards is not enough there.

# %% [markdown]
# ## 5. Large pretrained models
#
# Some models are trained on millions of cells before you use them. scGPT, for example, learned from more than 33 million cells (Cui et al. 2024). They are called **foundation models**. The questions stay the same as for any model, and two become more important.
#
# **Question 1: is it better than something simple?** Imagine a model that predicts the expression of 2000 genes after a gene was switched off. Its predictions agree with the measurement at $r = 0.97$. Impressive? We compare it with a "model" that says: *nothing changes*.

# %%
genes = 2000
before = rng.normal(3, 1.5, genes)
change = np.where(rng.random(genes) < 0.1, rng.normal(0, 1, genes), 0)                  # one gene in ten reacts
after = before + change + rng.normal(0, 0.1, genes)
predictions = {"nothing changes": before + rng.normal(0, 0.1, genes),
               "a poor model": before + rng.normal(0, 0.3, genes),
               "a good model": before + 0.8 * change + rng.normal(0, 0.1, genes)}
agree = lambda a, b: np.corrcoef(a, b)[0, 1]
print(pd.DataFrame({name: [agree(p, after), agree(p - before, after - before)] for name, p in predictions.items()}, index=["r of the expression", "r of the change"]).T.round(2).to_string())

# %% [markdown]
# **What you see.** "Nothing changes" also reaches 0.97 to 0.98. A high gene stays a high gene, whatever we do, so every prediction agrees with the measurement. A model that is worse than "nothing changes" still gets 0.95. Only the second column asks the right question: does the model know what *changes*?
#
# This is not only theory. Ahlmann-Eltze et al. (2025) tested five foundation models and two other deep models on exactly this task. None was better than very simple baselines. Kedzierska et al. (2025) used scGPT and Geneformer without any further training, and in some cases simpler methods were better. Wu et al. (2025) compared six such models on many tasks: they are useful in many places, no one is best everywhere, and simple models often fit a single data set better.
#
# **Question 2: has the model seen the test before?** If your "new" cells were already in the millions of training cells, the test is not a test. Kapoor and Narayanan (2023) found such leaks in 17 fields of science.
#
# ### Example 3: A leak by hand
#
# **Goal.** A model cannot tell two cell types apart; it guesses. But 40% of the test cells were in its training, and it remembers them. Which accuracy do we measure?

# %%
print(f"{0.4 * 1 + 0.6 * 0.5:.0%}")

# %% [markdown]
# **What you see.** 70%, for a model that knows nothing about new cells.

# %% [markdown]
# ## 6. What to do when
#
# | Situation | Do this |
# |---|---|
# | "which genes does the model use?" | permutation importance on new patients |
# | genes that go up and down together | shuffle them as one group |
# | "why this patient?" | Shapley values, with the average as the start |
# | a list of top genes for a paper | repeat with new samples of the patients, and report how often each gene is on top |
# | a surprising top gene | check batch, hospital, day, sex and age first |
# | a pretrained model | compare with "nothing changes", an average, and a [linear model](../../../docs/terms/linear-regression.md); look for your test data in its training data |
# | "so this gene causes the disease" | no. Do an experiment, or go to Module 32 |

# %% [markdown]
# ## What to take away
#
# 1. An explanation is about the model. The model can be wrong or can cheat.
# 2. Twins share the credit, so an important gene can look unimportant.
# 3. Compute the importance with patients that the model has not seen.
# 4. Test in a new hospital before you believe the top gene.
# 5. A large model must beat a simple one, on data that it has never seen.
#
# ## Sources
#
# - Ahlmann-Eltze C, Huber W, Anders S (2025). Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nature Methods* 22(8):1657-1661. [doi](https://doi.org/10.1038/s41592-025-02772-6)
# - Altmann A, Tolosi L, Sander O, Lengauer T (2010). Permutation importance: a corrected feature importance measure. *Bioinformatics* 26(10):1340-1347. [doi](https://doi.org/10.1093/bioinformatics/btq134)
# - Cui H, et al. (2024). scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nature Methods* 21(8):1470-1480. [doi](https://doi.org/10.1038/s41592-024-02201-0)
# - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
# - Kedzierska KZ, Crawford L, Amini AP, Lu AX (2025). Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biology* 26:101. [doi](https://doi.org/10.1186/s13059-025-03574-x)
# - Lundberg SM, et al. (2020). From local explanations to global understanding with explainable AI for trees. *Nature Machine Intelligence* 2(1):56-67. [doi](https://doi.org/10.1038/s42256-019-0138-9)
# - Rudin C (2019). Stop explaining black box machine learning models for high stakes decisions and use interpretable models instead. *Nature Machine Intelligence* 1(5):206-215. [doi](https://doi.org/10.1038/s42256-019-0048-x)
# - Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. *BMC Bioinformatics* 9:307. [doi](https://doi.org/10.1186/1471-2105-9-307)
# - Wu J, et al. (2025). Biology-driven insights into the power of single-cell foundation models. *Genome Biology* 26:334. [doi](https://doi.org/10.1186/s13059-025-03781-6)
# - Zech JR, et al. (2018). Variable generalization performance of a deep learning model to detect pneumonia in chest radiographs: a cross-sectional study. *PLoS Medicine* 15(11):e1002683. [doi](https://doi.org/10.1371/journal.pmed.1002683)
#
# **Next:** [Case study C5 Real data, real problems](../case_studies/C5_messy_real_data.ipynb).
