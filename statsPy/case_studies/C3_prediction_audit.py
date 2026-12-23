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
# # Case study 3: Audit a biomarker classifier
#
# **Curriculum link:** Topics 18, 21, 31
# ([Topic 31](../../../docs/topics/topic-31-statistical-learning-and-biomarker-prediction.md))
# **Core modules used:** 14 (groups of similar patients), 31 (prediction).
#
# **Reading order:** step 40 of 72, about 30 minutes.
# **Next:** [C4 A causal question](C4_causal_question.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 31 showed how to test a prediction: only with people whom the model has never seen. Module 34 gave us a check for a whole pipeline: it must find nothing when there is nothing. Now we use both on a claim that looks very good.
#
# **The claim.** A group writes:
#
# > *"We found a signature of 40 genes that predicts who will respond to the treatment. In 200 patients from 4 hospitals, the [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) is 0.85."*
#
# In the methods section we find four steps:
#
# 1. Measure 2,000 genes in all patients.
# 2. Keep the 40 genes that differ most between responders and the others, **using all patients**.
# 3. Make 10 random folds. Train on 9, test on 1, and so on.
# 4. Report the AUC.
#
# **Why be careful?** Wong et al. (2021) tested a program that warns of sepsis, a dangerous reaction to an infection. It was in use at hundreds of hospitals. In their own hospital the AUC was only 0.63, and the program missed 67% of the patients with sepsis. A model must prove itself in new places.

# %% [markdown]
# ## What you will learn
#
# | Question of the audit | Tool |
# |---|---|
# | Did the test patients help to build the model? | choose the genes inside the folds |
# | Are the test patients really new? | leave out whole hospitals |
# | Does the pipeline find something in nothing? | shuffle the outcome |
# | Is it better than what the doctor knows already? | a simple model with stage and age |
# | How do I report it? | a short audit |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import prediction, plots                # course library

course.setup("C3_prediction_audit")
rng = np.random.default_rng(3)

# %% [markdown]
# ## 1. Repeat the claim
#
# We make data like those of the group. The hospitals differ: each measures the genes a little differently, and in some hospitals more patients respond. Whether a patient responds depends on the stage of the disease, the age and the hospital.

# %%
def make_study(rng, n=200, genes=2000):
    """Patients from four hospitals: gene table X, response y, hospital, and stage and age."""
    hospital = np.arange(n) % 4
    stage, age = rng.integers(1, 5, n), rng.normal(60, 10, n)
    X = rng.normal(size=(n, genes)) + rng.normal(0, 0.5, (4, genes))[hospital]             # each hospital shifts each gene a little
    score = np.array([-1.5, -0.5, 0.5, 1.5])[hospital] + 0.9 * (stage - 2.5) + 0.05 * (age - 60)
    return X, rng.binomial(1, 1 / (1 + np.exp(-score))), hospital, np.column_stack([stage, age])

X, y, hospital, clinical = make_study(rng)
print(pd.DataFrame({"patients": np.bincount(hospital), "responders": np.bincount(hospital, weights=y).astype(int)}, index=["hospital A", "hospital B", "hospital C", "hospital D"]).to_string())

def reported_pipeline(X, y, rng):
    best = prediction.rank_genes(X, y)                                                      # chosen with ALL patients
    return prediction.cross_validated_auc(X, y, rng.permutation(len(y)) % 10, 40, genes_chosen_before=best)

print(f"\nthe pipeline of the group: AUC = {reported_pipeline(X, y, rng):.2f}")

# %% [markdown]
# **What you see.** We get about the same AUC as the group. An AUC of 0.5 is guessing, 1 is perfect, so this looks very good.
#
# Did you notice something in the code? The response depends on the stage, the age and the hospital. **It does not depend on any gene.** The signature cannot know anything about the disease. So where does the AUC come from?

# %% [markdown]
# ## 2. First leak: the genes were chosen with the test patients
#
# Among 2,000 genes, some differ between the two groups by chance. Step 2 collects exactly those, *in all patients*, also in those who are used for the test later. The test patients helped to choose the genes, so the test is not fair.
#
# The clearest proof is the check from Module 34. We **shuffle the response**. Now nothing can be predicted, and an honest pipeline must give 0.5.

# %%
def genes_inside(X, y, rng):
    return prediction.cross_validated_auc(X, y, rng.permutation(len(y)) % 10, 40)           # chosen again in every fold

shuffled = np.array([(reported_pipeline(X, wrong, rng), genes_inside(X, wrong, rng)) for wrong in (rng.permutation(y) for _ in range(50))])
fig, ax = plt.subplots(figsize=(8, 3.2))
for column, colour, label in [(0, "red", "genes chosen with all patients"), (1, "blue", "genes chosen inside the folds")]:
    ax.hist(shuffled[:, column], np.arange(0.2, 1.01, 0.02), color=plots.PALETTE[colour], label=label, alpha=0.8)
ax.axvline(0.5, color="black", ls="--")
ax.set(xlabel="AUC with a shuffled response (dashed: guessing)", ylabel="shuffles")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "shuffled_response")
print(f"average AUC with a shuffled response: genes chosen with all patients {shuffled[:, 0].mean():.2f}, inside the folds {shuffled[:, 1].mean():.2f}")

# %% [markdown]
# **What you see.** Red: the pipeline of the group finds an AUC of more than 0.8 **in pure noise**. Blue: with the genes chosen inside each fold, the average is about 0.5, as it must be.
#
# This is an old and common mistake. Ambroise and McLachlan (2002) showed it with published cancer data. Kapoor and Narayanan (2023) collected reviews from 17 fields of science, and found leaks of different kinds in 294 papers.
#
# The rule: **everything that looks at the outcome belongs inside the fold.** Varma and Simon (2006) show the same for choosing the settings of a model.

# %% [markdown]
# ## 3. Second leak: the test patients come from known hospitals
#
# Now we use the true response again, with the genes chosen inside the folds.

# %%
print(f"genes chosen inside the folds: AUC = {genes_inside(X, y, rng):.2f}")

# %% [markdown]
# **What you see.** Lower, but clearly better than guessing. And still no gene matters! This pipeline passed the shuffle check, so the check did not warn us of the second leak.
#
# **Why?** The model has learned to recognise the **hospital**. Each hospital leaves a trace in the genes, and in hospital D most patients respond. So "looks like hospital D" is a good guess for "will respond". With random folds, each test patient has colleagues from the same hospital in the training data. In a new hospital, this knowledge is worth nothing.
#
# The honest question is: how good is the model in a hospital that it has never seen? So we leave out **one whole hospital** at a time, train on the other three, and compute the AUC inside the hospital that was left out.

# %%
def new_hospital(score_for, y, hospital):
    """Average AUC inside a hospital that was not used for training. score_for(train, test) gives the scores."""
    return np.mean([prediction.auc(score_for(hospital != h, hospital == h), y[hospital == h]) for h in np.unique(hospital)])

def signature(X, y):
    return lambda train, test: prediction.centroid_score(X[train], y[train], X[test], prediction.rank_genes(X[train], y[train])[:40])

print(f"in a new hospital: AUC = {new_hospital(signature(X, y), y, hospital):.2f}")

# %% [markdown]
# **What you see.** Close to 0.5: guessing.
#
# ### Example 1: Is this only our one data set?
#
# **Goal.** 200 patients are few, and one AUC is uncertain. We make 30 new studies, and compute the three numbers in each.

# %%
def clinical_model(clinical, y):
    def score(train, test):
        design = np.column_stack([np.ones(len(y)), clinical])
        return design[test] @ np.linalg.lstsq(design[train], y[train].astype(float), rcond=None)[0]
    return score

rows = []
for _ in range(30):
    Xs, ys, hs, cs = make_study(rng)
    rows.append((reported_pipeline(Xs, ys, rng), genes_inside(Xs, ys, rng), new_hospital(signature(Xs, ys), ys, hs), new_hospital(clinical_model(cs, ys), ys, hs)))
names = ["as reported", "genes chosen inside the folds", "and tested in a new hospital", "only stage and age, new hospital"]
many = pd.DataFrame(rows, columns=names)

fig, ax = plt.subplots(figsize=(8.4, 3.4))
for row, (name, colour) in enumerate(zip(names, ("red", "orange", "blue", "green"))):
    ax.scatter(many[name], row + rng.uniform(-0.18, 0.18, len(many)), s=14, color=plots.PALETTE[colour])
    ax.text(1.02, row, f"mean {many[name].mean():.2f}", va="center")
ax.axvline(0.5, color="black", ls="--")
ax.set_yticks(range(4), names)
ax.invert_yaxis()
ax.set(xlim=(0.3, 1.15), xticks=np.arange(0.3, 1.01, 0.1), xlabel="AUC, one dot for each study (dashed: guessing)")
course.show(fig, "each_fix")

# %% [markdown]
# **What you see.** Look at the first three rows. Each repair takes something away, and in the end nothing is left. A single study can still give 0.6 or 0.4 by chance. That is why a small test set proves little, in both directions.

# %% [markdown]
# ## 4. Is it better than what the doctor knows already?
#
# The claim does not mention stage and age, but every doctor knows them. A signature is useful only if it adds something. So a **simple model with stage and age** belongs in every such paper. (We use a [linear model](../../../docs/terms/linear-regression.md) of the 0/1 response. For the *order* of the patients, which is all that the AUC needs, this is enough here.)
#
# **What you see** in the last row of the figure: stage and age alone reach an AUC of nearly 0.8 in a new hospital. The 40 genes, for which 2,000 were measured, reach 0.5.

# %% [markdown]
# ## 5. How it should have been done
#
# | Step | As reported | Better |
# |---|---|---|
# | choose genes | with all patients | inside each training part |
# | test | random folds | leave out whole hospitals, then a new study |
# | compare | with guessing | with stage and age |
# | check | none | shuffle the outcome: is the AUC 0.5? |
# | report | one AUC | AUC with an interval, [calibration](../../../docs/terms/calibration.md), all steps |
#
# For the report there is a checklist: TRIPOD+AI (Collins et al. 2024) lists 27 items that a paper about a prediction model should contain.
#
# **The audit in a few sentences:**
#
# > *The AUC of 0.85 cannot be trusted. The genes were chosen with all patients, also with the test patients. With a shuffled response the same pipeline still gives more than 0.8. In addition, test and training patients come from the same hospitals, and the model partly recognises the hospital. After both repairs the signature is no better than guessing. Stage and age alone are clearly better. We advise to repeat the analysis with the genes chosen inside the folds and whole hospitals left out, and to test the final model in a new study.*

# %% [markdown]
# ## What to take away
#
# 1. A very good AUC is a reason to look for a leak.
# 2. Ask of each step: did it see the outcome of the test patients?
# 3. Ask of the test patients: are they as new as the patients for whom the model is meant?
# 4. Shuffle the outcome and run the *whole* pipeline. It must give 0.5. This finds the first kind of leak, but not the second.
# 5. Compare with the simple things that are already known.
#
# ## Sources
#
# - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
# - Collins GS, et al. (2024). TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 385:e078378. [doi](https://doi.org/10.1136/bmj-2023-078378)
# - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
# - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
# - Wong A, et al. (2021). External validation of a widely implemented proprietary sepsis prediction model in hospitalized patients. *JAMA Internal Medicine* 181(8):1065-1070. [doi](https://doi.org/10.1001/jamainternmed.2021.2626)
#
# **Next:** [C4 A causal question](C4_causal_question.ipynb).
