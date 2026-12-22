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
# **Core modules used:** 14, 18, 31
#
# **Reading order:** step 40 of 72, about 30 minutes.
# **Next:** [C4 A causal question](C4_causal_question.ipynb).
#
# **Where this fits.** C3 audits a published-style prediction claim, using
# Module 31. Patients from one hospital are alike, as cells from one donor are
# in Module 14, and the split into folds must respect that.
#
# ## The brief
#
# A group reports a 40-gene signature that predicts treatment response with a
# very high [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) in 200 patients from 4 hospitals. Their
# pipeline, paraphrased:
#
# > 1. Standardise all 2,000 genes across the full cohort.
# > 2. Keep the 40 genes most associated with response ([t-test](../../../docs/terms/t-test.md) on all patients).
# > 3. Fit a classifier on those 40 genes.
# > 4. Report 10-fold cross-validated AUC.
#
# Hidden in this: gene selection before splitting (the big leak), and random
# folds that put patients from the same hospital in training and test, while
# hospitals differ in both expression and response rate. Also missing: a
# clinical baseline (stage and age) to beat.
#
# ## Setup: data and tools
#
# **What this cell does.** Simulates 200 patients from 4 sites. Response
# depends on stage, age, site and weakly on 3 genes; each site shifts every
# gene. Defines AUC, a nearest-centroid classifier with top-$k$ gene selection
# (as in Module 31) and a cross-validation function that can select genes
# inside or outside the folds. **Output:** a summary table.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("C3_prediction_audit")
rng = np.random.default_rng(303)
n, P = 200, 2000
site = rng.integers(0, 4, n); stage = rng.integers(1, 4, n); age = rng.normal(60, 10, n)
X = rng.normal(size=(n, P)) + rng.normal(0, 0.5, (4, P))[site]
logit = -2.2 + 0.7 * stage + 0.03 * (age - 60) + np.array([-0.8, -0.3, 0.3, 0.8])[site] + 0.4 * X[:, :3].sum(1) / np.sqrt(3)
y = rng.binomial(1, 1 / (1 + np.exp(-logit)))
def auc(s, y_):
    r = st.rankdata(s); n1 = y_.sum(); return (r[y_ == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y_) - n1))
def top_genes(X_, y_, k):
    a, b = X_[y_ == 1], X_[y_ == 0]
    t = (a.mean(0) - b.mean(0)) / np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b)); return np.argsort(-np.abs(t))[:k]
def centroid_score(Xtr, ytr, Xte, genes):
    m1, m0 = Xtr[ytr == 1][:, genes].mean(0), Xtr[ytr == 0][:, genes].mean(0)
    return (Xte[:, genes] - (m1 + m0) / 2) @ (m1 - m0)
def cv_auc(fold, select_inside=True, k=40):
    s = np.empty(n); genes_all = top_genes(X, y, k)
    for f in np.unique(fold):
        te = fold == f; genes = top_genes(X[~te], y[~te], k) if select_inside else genes_all
        s[te] = centroid_score(X[~te], y[~te], X[te], genes)
    return auc(s, y)
random_fold = rng.permutation(np.arange(n) % 10)
show_table(pd.DataFrame({"patients": np.bincount(site), "responders": np.bincount(site, weights=y).astype(int)}, index=[f"site {k + 1}" for k in range(4)]).T)

# %% [markdown]
# ## Step 1: Reproduce their number
#
# **Goal.** Run the reported pipeline: 10 random folds, with the 40 genes
# selected once on **all** patients.

# %%
auc_reported = cv_auc(random_fold, select_inside=False)
print(f"reported pipeline: CV AUC = {auc_reported:.3f}")

# %% [markdown]
# **What you see.** An impressive AUC, above 0.8.
#
# **Why.** The 40 genes were chosen because they separated responders
# from non-responders in these very patients, including every test fold.
# Ambroise and McLachlan (2002) showed this for published cancer signatures:
# with the selection inside the cross-validation, error rates that had looked
# like zero were not.
#
# ## Step 2: Fix the leaks one at a time
#
# **What this cell does.** Computes the CV AUC (averaged over 5 fold
# assignments) for: the reported pipeline; selection inside the folds; and
# selection inside folds with leave-one-site-out folds. **Output:** a figure.

# %%
def avg(fn, reps=5):
    return np.mean([fn(rng.permutation(np.arange(n) % 10)) for _ in range(reps)])
steps = {"reported\n(select on all)": avg(lambda f: cv_auc(f, False)),
         "select inside\nfolds": avg(lambda f: cv_auc(f, True)),
         "select inside +\nleave-site-out": cv_auc(site, True)}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.bar(list(steps), list(steps.values()), color=[COLORS["red"], COLORS["orange"], COLORS["blue"]]); ax.axhline(0.5, ls="--", color="black")
ax.set_ylim(0.4, 1); ax.set_ylabel("cross-validated AUC"); ax.set_title("Each fix removes optimism")
show(fig, "leak_steps")

# %% [markdown]
# **Goal.** Compute how many AUC points each fix removed.

# %%
vals = list(steps.values())
print(f"selection leak: {vals[0] - vals[1]:.3f};  site leak: {vals[1] - vals[2]:.3f}")

# %% [markdown]
# **What you see.** Each fix lowers the AUC, and after both it is near 0.5.
# How the loss splits between the two leaks depends on the simulated patients:
# the Python and R versions of this page draw different patients and split it
# differently. So fix both leaks; do not guess which one matters.
#
# **Why.** Every step that looks at the outcome must be repeated inside
# each fold (Varma and Simon 2006). Leaks like this are common: Kapoor and
# Narayanan (2023) found them in 17 fields, affecting 294 papers. Site [leakage](../../../docs/terms/data-leakage.md) matters when hospitals differ in both the features and the
# outcome: a model can then partly recognise the hospital.
#
# ## Step 3: The clinical baseline
#
# **What this cell does.** Fits a [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) on stage and age, with
# leave-site-out folds, and compares its AUC with the honest gene AUC. The
# [design matrix](../../../docs/terms/design-matrix.md) has an intercept and the two clinical variables. **Output:** two
# AUCs.

# %%
Z = np.column_stack([np.ones(n), stage, age])
s_clin = np.empty(n)
for f in range(4):
    te = site == f
    b = sm.Logit(y[~te], Z[~te]).fit(disp=0).params; s_clin[te] = Z[te] @ b
auc_clin = auc(s_clin, y)
print(f"clinical baseline AUC = {auc_clin:.3f};  honest gene AUC = {steps['select inside +' + chr(10) + 'leave-site-out']:.3f}")

# %% [markdown]
# **What you see.** The honest gene AUC is just below 0.5: in a new hospital
# the signature is no better than a coin toss. Stage and age do slightly
# better, but they are not far from 0.5 either.
#
# **Why.** A signature is useful only if it adds to what is already
# known. This one adds nothing to two variables that are in every patient file.
#
# ## Step 4: How many samples are there per predictor?
#
# **Goal.** Events per variable (eq. (31.12a)): the smaller class
# divided by the number of candidate predictors (all 2,000 genes were
# candidates).

# %%
epv = min(y.sum(), n - y.sum()) / P
print(f"EPV = {epv:.3f}")

# %% [markdown]
# **What you see.** Well below 1: there are far more candidate genes than
# patients in the smaller class. With so many candidates, some genes separate
# the groups by luck alone, and step 1 shows what choosing them does.
#
# **Why.** EPV counts candidates, not the survivors of selection;
# selecting 40 from 2,000 uses up the [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) of all 2,000.
#
# ## The audit, in four sentences
#
# 1. The reported AUC comes from two leaks: genes selected on the test patients,
#    and test patients from hospitals the model had already seen.
# 2. With selection inside the folds and hospitals held out, the signature is
#    no better than chance.
# 3. It does not beat stage and age.
# 4. An external cohort, a pre-specified pipeline and a clinical baseline are
#    the minimum before any claim.
#
# ## Sources
#
# - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
# - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
# - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
#
# **Next:** [C4](C4_causal_question.ipynb).
