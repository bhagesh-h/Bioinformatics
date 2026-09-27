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
# # Exercise 3: Audit a biomarker classifier
#
# **Curriculum link:** `stats.md` -> Topics 18, 21, 31
# ([Topic 31](../../../stats.md#topic-31-statistical-learning-and-biomarker-prediction))
# **Core modules used:** 18, 21, 31, 28b
#
# **Next:** [E4 A causal question](E4_causal_question.ipynb).
#
# **Where this fits.** E3 audits a published-style prediction claim, using
# Module 31 and the donor and site logic of Applied 21.
#
# ## The brief
#
# A group reports a 40-gene signature that predicts treatment response with a
# very high [cross-validated](../../../glossary.md#cross-validation) [AUC](../../../glossary.md#auc) in 200 patients from 4 hospitals. Their
# pipeline, paraphrased:
#
# > 1. Standardise all 2,000 genes across the full cohort.
# > 2. Keep the 40 genes most associated with response ([t-test](../../../glossary.md#t-test) on all patients).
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
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("E3_prediction_audit")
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
# ## Q1: Reproduce their number
#
# **Your task.** Run the reported pipeline: 10 random folds, with the 40 genes
# selected once on **all** patients.
#
# **What you should see.** An impressive AUC (around 0.9 or more).

# %%
with exercise():
    auc_reported = cv_auc(random_fold, select_inside=___)
    print(f"reported pipeline: CV AUC = {auc_reported:.3f}")
## SOLUTION (uncomment to check)
# auc_reported = cv_auc(random_fold, select_inside=False)
# print(f"reported pipeline: CV AUC = {auc_reported:.3f}")

# %% [markdown]
# **Explanation.** The 40 genes were chosen because they separated responders
# from non-responders in these very patients, including every test fold.
#
# ## Q2: Fix the leaks one at a time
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
# **Your task.** Compute how many AUC points each fix removed.
#
# **What you should see.** Most of the optimism disappears when selection
# moves inside the folds; leave-site-out removes a little more.

# %%
with exercise():
    vals = list(steps.values())
    print(f"selection leak: {vals[0] - vals[1]:.3f};  site leak: {vals[1] - ___:.3f}")
## SOLUTION (uncomment to check)
# vals = list(steps.values())
# print(f"selection leak: {vals[0] - vals[1]:.3f};  site leak: {vals[1] - vals[2]:.3f}")

# %% [markdown]
# **Explanation.** Selection outside the loop is almost always the dominant
# leak. Site [leakage](../../../glossary.md#data-leakage) matters when hospitals differ in both the features and the
# outcome: a model can then partly recognise the hospital.
#
# ## Q3: The clinical baseline
#
# **What this cell does.** Nothing yet: you fit a [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) on
# stage and age, with leave-site-out folds.
#
# **Your task.** Complete the [design matrix](../../../glossary.md#design-matrix) with the two clinical variables.
#
# **What you should see.** A clinical AUC comparable to, or better than, the
# honest gene AUC.

# %%
with exercise():
    Z = np.column_stack([np.ones(n), stage, ___])
    s_clin = np.empty(n)
    for f in range(4):
        te = site == f
        b = sm.Logit(y[~te], Z[~te]).fit(disp=0).params; s_clin[te] = Z[te] @ b
    auc_clin = auc(s_clin, y)
    print(f"clinical baseline AUC = {auc_clin:.3f};  honest gene AUC = {steps['select inside +' + chr(10) + 'leave-site-out']:.3f}")
## SOLUTION (uncomment to check)
# Z = np.column_stack([np.ones(n), stage, age])
# s_clin = np.empty(n)
# for f in range(4):
#     te = site == f
#     b = sm.Logit(y[~te], Z[~te]).fit(disp=0).params; s_clin[te] = Z[te] @ b
# auc_clin = auc(s_clin, y)
# print(f"clinical baseline AUC = {auc_clin:.3f};  honest gene AUC = {steps['select inside +' + chr(10) + 'leave-site-out']:.3f}")

# %% [markdown]
# **Explanation.** A signature is useful only if it adds to what is already
# known. Here the honest gene AUC is modest and the clinical variables alone do
# about as well or better.
#
# ## Q4: How many samples are there per predictor?
#
# **Your task.** Events per variable (eq. (31.12a)): the smaller class
# divided by the number of candidate predictors (all 2,000 genes were
# candidates).
#
# **What you should see.** Well below 1: a regime where discovering a reliable
# 40-gene signature is not possible.

# %%
with exercise():
    epv = min(y.sum(), n - y.sum()) / ___
    print(f"EPV = {epv:.3f}")
## SOLUTION (uncomment to check)
# epv = min(y.sum(), n - y.sum()) / P
# print(f"EPV = {epv:.3f}")

# %% [markdown]
# **Explanation.** EPV counts candidates, not the survivors of selection;
# selecting 40 from 2,000 uses up the [degrees of freedom](../../../glossary.md#degrees-of-freedom) of all 2,000.
#
# ## The audit, in four sentences
#
# 1. The reported AUC comes mostly from selecting genes on the test patients.
# 2. With selection inside the folds and hospitals held out, performance is
#    modest.
# 3. The signature does not clearly beat stage and age.
# 4. An external cohort, a pre-specified pipeline and a clinical baseline are
#    the minimum before any claim.
#
# **Next:** [E4](E4_causal_question.ipynb).
