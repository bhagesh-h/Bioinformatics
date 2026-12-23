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
# # Case study 5: Real data, real problems
#
# **Curriculum link:** Topics 2, 3, 13, 15, 31, 50 combined
# **Assumes:** `02`, `03`, `13`, `15`, `31`, `50`.
# **Reading order:** step 74 of 74, about 45 minutes.
#
# **Next:** this is the last case study. Return to the [course map](https://bhagesh-h.github.io/Bioinformatics/).

# %% [markdown]
# ## Where we are
#
# Every module simulated its data, so that we always knew the truth. Real
# data are messier in ways no simulation fully predicts: values are missing,
# the same person appears twice, scores are recorded on odd scales, and
# measurements taken in a row are not independent. This case study works
# through two small, real, public datasets that ship with R (and are saved
# in `data/real/` so Python can read them too):
#
# - **Wisconsin breast biopsies** (`MASS::biopsy`): 699 fine-needle biopsies,
#   nine cell features scored 1 to 10 by a pathologist, and the diagnosis
#   (benign or malignant). Original source: Wolberg and Mangasarian (1990).
# - **New York air quality** (`datasets::airquality`): daily ozone, sunlight,
#   wind and temperature for May to September 1973.
#
# Each step finds one real problem, measures what it does, and fixes it with
# a tool from an earlier module.

# %% [markdown]
# ## Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: tests
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots, testing   # course library

course.setup("C5_messy_real_data")
rng = np.random.default_rng(5)
biopsy = pd.read_csv(course_root / "data" / "real" / "biopsy.csv", dtype={"ID": str})
air = pd.read_csv(course_root / "data" / "real" / "airquality.csv")
features = [f"V{k}" for k in range(1, 10)]
print(f"biopsy: {biopsy.shape[0]} rows, {biopsy.ID.nunique()} distinct patient IDs, "
      f"{biopsy[features].isna().sum().sum()} missing values (all in V6)")
print(biopsy["class"].value_counts().to_dict())

# %% [markdown]
# ## Step 1: What is the unit? Repeated patient IDs
#
# There are 699 rows but fewer distinct IDs: some patients were biopsied more
# than once. Rows from the same patient are not independent (the unit of
# Foundations 1; Lazic et al. 2018). For a model of "is this biopsy
# malignant", we keep one row per patient (the first), and count how much that
# changes the sample size.

# %%
repeats = biopsy.ID.value_counts()
print(f"IDs seen more than once: {np.sum(repeats > 1)} (the most often: {repeats.max()} times)")
patients = biopsy.drop_duplicates("ID", keep="first").reset_index(drop=True)
print(f"one row per patient: {len(patients)} rows")

# %% [markdown]
# **What you see.** Several dozen IDs repeat, some many times. The analysis
# below uses one row per patient. (Some repeated IDs may be different
# patients sharing an ID by mistake; with real data you would ask the data
# owner.)

# %% [markdown]
# ## Step 2: Missing values: who is missing?
#
# Feature V6 ("bare nuclei") is missing for some biopsies. Dropping them is
# safe only if missingness is unrelated to the outcome (missing completely
# at random, Module 15). We check whether the diagnosis differs between
# biopsies with and without V6, with the [chi-squared](../../../docs/terms/chi-square-distribution.md) test of Module 07.

# %%
missing = patients.V6.isna()
table = pd.crosstab(missing, patients["class"])
print(table)
x2, p_missing, _ = testing.chi_square_2x2(table.values)
print(f"is missingness related to the diagnosis? chi-squared p = {p_missing:.3f} "
      f"(malignant among missing: {table.loc[True, 'malignant'] / table.loc[True].sum():.0%}, "
      f"among observed: {table.loc[False, 'malignant'] / table.loc[False].sum():.0%})")
print(f"Fisher's exact test (safer with small counts): p = {stats.fisher_exact(table.values).pvalue:.3f}")

# %% [markdown]
# **What you see.** Biopsies with missing V6 are mostly benign, more so than
# the rest. The chi-squared p is near 0.05, but one cell has an expected count
# below 5, so Fisher's exact test (Module 07) is the safer check, and it gives
# a similar answer: missingness may well be related to the diagnosis. Dropping
# these biopsies would slightly change the case mix. Here they are few, so we
# compare two simple choices in Step 4: drop them, or fill V6 with the median
# of the observed values (a single imputation, which understates uncertainty;
# Module 15 describes multiple imputation, and Sterne et al. 2009 explain how
# to report it).

# %% [markdown]
# ## Step 3: Scores on a 1-to-10 scale
#
# The features are ordinal scores, not measurements (Module 02). Most sit at
# 1, with a long tail. Treating them as numbers in a [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md)
# assumes each step on the scale adds the same log-odds; that is a modelling
# choice to state, not a fact. A quick check: the malignant share at each
# score of one feature.

# %%
share = patients.groupby("V1")["class"].apply(lambda c: np.mean(c == "malignant"))
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.6))
left.bar(share.index, share.values, color=plots.PALETTE["blue"])
left.set_xlabel("V1 (clump thickness score)")
left.set_ylabel("share malignant")
left.set_title("The malignant share rises with the score")
right.hist(patients.V1, bins=np.arange(0.5, 11), color=plots.PALETTE["light"])
right.set_xlabel("V1 score")
right.set_ylabel("patients")
right.set_title("Scores pile up at the low end")
course.show(fig, "scores")

# %% [markdown]
# **What you see.** The share of malignant biopsies rises steadily with the
# score, roughly as a straight line on the log-odds scale would, so using the
# score as a number is reasonable here. `groupby(...).apply(...)` computes the
# malignant share within each score.

# %% [markdown]
# ## Step 4: A classifier, honestly validated
#
# A logistic regression (Module 13) on all nine scores, judged by
# [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) (Module 31), under the two missing-value choices.

# %%
def auc(scores, labels):
    """Area under the ROC curve: chance that a random case scores above a random control."""
    cases, controls = scores[labels == 1], scores[labels == 0]
    return np.mean(cases[:, None] > controls[None, :]) + 0.5 * np.mean(cases[:, None] == controls[None, :])


def cross_validated_auc(data, n_folds, rng):
    X = np.column_stack([np.ones(len(data)), data[features].values])
    y = (data["class"] == "malignant").values.astype(float)
    folds = np.array_split(rng.permutation(len(y)), n_folds)
    predictions = np.empty(len(y))
    for held_out in folds:
        train = np.setdiff1d(np.arange(len(y)), held_out)
        fit = models.GeneralizedLinearModel(X[train], y[train], ["intercept"] + features, family="binomial")
        predictions[held_out] = X[held_out] @ fit.coef
    return auc(predictions, y)


dropped = patients.dropna()
filled = patients.fillna({"V6": patients.V6.median()})
print(f"cross-validated AUC: dropping missing rows {cross_validated_auc(dropped, 10, rng):.3f} (n = {len(dropped)}); "
      f"median-filled {cross_validated_auc(filled, 10, rng):.3f} (n = {len(filled)})")

# %% [markdown]
# **What you see.** The scores separate benign from malignant biopsies very
# well, and the missing-value choice barely matters here because so few
# values are missing. With real data, always report how missing values were
# handled and check that the conclusion does not hinge on it.

# %% [markdown]
# ## Step 5: Air quality: skew, missing days and time
#
# The second dataset measures ozone daily. Three real problems appear at once:
# ozone is right-skewed (Module 03), about a quarter of days are missing
# (Module 15), and consecutive days are alike (Module 50). We model log ozone
# from temperature and wind on the days with complete data, then look at the
# [residuals](../../../docs/terms/residual.md) in time order.

# %%
complete = air.dropna(subset=["Ozone", "Temp", "Wind"]).reset_index(drop=True)
print(f"{air.Ozone.isna().sum()} of {len(air)} days miss ozone; skewness of ozone {stats.skew(complete.Ozone):.2f}, "
      f"of log ozone {stats.skew(np.log(complete.Ozone)):.2f}")
X = np.column_stack([np.ones(len(complete)), complete.Temp, complete.Wind])
fit = models.LinearModel(X, np.log(complete.Ozone), ["intercept", "temperature", "wind"])
course.show_table(fit.table(), digits=4)
residuals = fit.residuals
lag1 = np.corrcoef(residuals[:-1], residuals[1:])[0, 1]
log_ozone = np.log(complete.Ozone.values)
print(f"lag-1 autocorrelation of log ozone itself: {np.corrcoef(log_ozone[:-1], log_ozone[1:])[0, 1]:.2f}")
n_eff = len(residuals) * (1 - lag1) / (1 + lag1)
print(f"lag-1 autocorrelation of residuals (between consecutive available days): {lag1:.2f};  "
      f"{len(residuals)} days worth about {n_eff:.0f} independent ones (eq. (50.2))")

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.6))
left.hist(complete.Ozone, bins=25, color=plots.PALETTE["light"])
left.set_xlabel("ozone (ppb)")
left.set_title("Ozone is right-skewed")
right.plot(residuals, "o-", markersize=3, color=plots.PALETTE["blue"])
right.axhline(0, color="black", linewidth=0.8)
right.set_xlabel("day (complete days, in order)")
right.set_ylabel("residual of log ozone")
right.set_title("Residuals in time order")
course.show(fig, "air_quality")

# %% [markdown]
# **What you see.** Log ozone is much less [skewed](../../../docs/terms/skewness.md) than ozone. Warmer, calmer
# days have more ozone. That agrees with later studies: in 74 areas of the
# eastern US, temperature was one of the two most important weather variables
# for daily ozone (Davis et al. 2011), and low wind speed went with high ozone
# in London, Paris and Rome (Bi et al. 2022). Once temperature and wind are in
# the model, the residuals are only weakly autocorrelated, so the effective
# number of days is close to the count and the table's [standard errors](../../../docs/terms/standard-error.md) are
# nearly right. That had to be checked, not assumed: ozone itself is strongly
# autocorrelated, and a model without temperature would leave runs in its
# residuals. (Missing days also break the sequence, so "consecutive" rows are
# not always consecutive days.)

# %% [markdown]
# ## What to take away
#
# 1. Count units before rows: repeated IDs are repeated measurements.
# 2. Ask who is missing, not just how many; check whether missingness
#    relates to the outcome.
# 3. Ordinal scores used as numbers are an assumption; check it against the
#    outcome.
# 4. Validate classifiers on held-out data, and check that the conclusion
#    survives other reasonable choices for missing values.
# 5. Transform skewed outcomes, and check residuals in time order for
#    [autocorrelation](../../../docs/terms/autocorrelation.md).
#
# ## Sources
#
# - Bi Z, Ye Z, He C, Li Y (2022). Analysis of the meteorological factors affecting the short-term increase in O3 concentrations in nine global cities during COVID-19. *Atmospheric Pollution Research* 13(9):101523. [doi](https://doi.org/10.1016/j.apr.2022.101523)
# - Davis J, Cox W, Reff A, Dolwick P (2011). A comparison of CMAQ-based and observation-based statistical models relating ozone to meteorological parameters. *Atmospheric Environment* 45(20):3481-3487. [doi](https://doi.org/10.1016/j.atmosenv.2010.12.060)
# - Lazic SE, Clarke-Williams CJ, Munafo MR (2018). What exactly is 'N' in cell culture and animal experiments? *PLoS Biology* 16(4):e2005282. [doi](https://doi.org/10.1371/journal.pbio.2005282)
# - Sterne JAC, et al. (2009). Multiple imputation for missing data in epidemiological and clinical research: potential and pitfalls. *BMJ* 338:b2393. [doi](https://doi.org/10.1136/bmj.b2393)
# - Wolberg WH, Mangasarian OL (1990). Multisurface method of pattern separation for medical diagnosis applied to breast cytology. *PNAS* 87(23):9193-9196. [doi](https://doi.org/10.1073/pnas.87.23.9193)
#
# **Next:** this is the last case study. Return to the [course map](https://bhagesh-h.github.io/Bioinformatics/).
