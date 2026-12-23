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
# # Module 49: Curves, qPCR and derived quantities
#
# **Curriculum link:** Topic 49, equations (49.1)-(49.6)
# ([Topic 49](../../../docs/topics/topic-49-curves-qpcr-and-derived-quantities.md))
# **Assumes:** `05`, `11`, `13`, `14`.
# **Reading order:** step 25 of 74, about 105 minutes.
#
# **Next:** [Module 50 Time, rhythms and hidden states](50_time_series_and_hidden_states.ipynb).

# %% [markdown]
# ## Where we are
#
# Three everyday lab calculations sit just outside the models so far.
#
# - A **dose-response curve** is S-shaped and flat at both ends, so neither
#   a straight line (Module 11) nor a [GLM](../../../docs/terms/generalised-linear-model.md) (Module 13) fits it. Its key
#   number, the dose that gives half the effect ($EC_{50}$), is a
#   parameter *inside* a curve. We fit it the way Module 13 fitted GLMs:
#   by a loop of [least-squares](../../../docs/terms/least-squares.md) steps.
# - **qPCR** reports a cycle number, $C_t$, that sits on a log scale. The
#   standard $\Delta\Delta C_t$ calculation is a difference of logs, and its
#   statistics are simple once you see that; the common mistakes are
#   counting wells instead of samples and assuming perfect efficiency.
# - Many clinical variables are **computed from other measurements**: LDL
#   cholesterol by the Friedewald formula, HOMA-IR from glucose and insulin,
#   a protein "surrogate" predicted from [CpGs](../../../docs/terms/cpg.md). Each carries the errors of its
#   inputs, which the delta method of Module 05 tracks.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the [four-parameter logistic](../../../docs/terms/four-parameter-logistic-curve.md) (Hill) curve and $EC_{50}$, eq. (49.1) | |
# | fitting a curve by Gauss-Newton steps, eq. (49.2) | a numerical Jacobian; `scipy.optimize.curve_fit` as the reference |
# | comparing $EC_{50}$ between drugs across independent experiments | |
# | qPCR efficiency from a standard curve, eq. (49.3); $\Delta\Delta C_t$ and the Pfaffl ratio, eq. (49.4) | |
# | technical versus biological replicates in qPCR | |
# | error carried into derived variables (Friedewald LDL, HOMA-IR), eq. (49.5) | a [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md) check of the delta method |
# | a predicted surrogate used as a predictor: [shrunken](../../../docs/terms/shrinkage-and-empirical-bayes.md) slope and too-small SE, eq. (49.6) | a two-stage [bootstrap](../../../docs/terms/bootstrap.md) |

# %% [markdown]
# ## 0. Setup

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
from scipy import optimize, stats        # scipy: curve fitting (reference) and distributions
import course                            # course helpers: course.show(), course.check()
from biostat import estimation, models, plots   # course library

course.setup("49_dose_response_and_qpcr")
rng = np.random.default_rng(49)

# %% [markdown]
# ## 1. The dose-response curve
#
# Cells are treated with 8 doses of a drug, from 0.01 to 100 uM, in 3
# replicate wells each, and viability is measured. The standard model is the
# **four-parameter logistic** (4PL), also called the Hill curve (Ritz et al.
# 2015) (eq. (49.1)):
#
# $$y = \text{bottom} + \frac{\text{top} - \text{bottom}}{1 + \left(x / EC_{50}\right)^{h}}$$
#
# where $x$ is the dose, "top" the response with no drug, "bottom" the
# response at very high doses, $EC_{50}$ the dose halfway between them, and
# $h$ the **Hill slope**, how steep the fall is. On a log-dose axis the
# curve is a symmetric S centred at $\log EC_{50}$. We fit $\log_{10}
# EC_{50}$ rather than $EC_{50}$ itself: it keeps the dose positive, and its
# uncertainty is close to symmetric on the log scale, as doses are.

# %%
# Saved in the course library as biostat/models.py
def four_parameter_logistic(dose, bottom, top, log10_ec50, hill):
    """The 4PL (Hill) dose-response curve, eq. (49.1)."""
    return bottom + (top - bottom) / (1 + (dose / 10 ** log10_ec50) ** hill)

def gauss_newton(curve, x, y, start, max_steps=100):
    """Least-squares fit of y = curve(x, *parameters) by Gauss-Newton steps
    (eq. (49.2)), with step halving if a step makes the fit worse.
    Returns the parameters, their standard errors, the residual SD and the
    path of the parameters."""
    parameters = np.asarray(start, dtype=float)
    path = [parameters]
    rss = np.sum((y - curve(x, *parameters)) ** 2)
    for _ in range(max_steps):
        residuals = y - curve(x, *parameters)
        jacobian = np.column_stack([
            (curve(x, *(parameters + step)) - curve(x, *(parameters - step))) / (2 * 1e-6)
            for step in np.eye(len(parameters)) * 1e-6])                # slope of the curve in each parameter
        move = np.linalg.solve(jacobian.T @ jacobian, jacobian.T @ residuals)
        size = 1.0
        while np.sum((y - curve(x, *(parameters + size * move))) ** 2) > rss and size > 1e-4:
            size /= 2                                                   # halve a step that overshoots
        parameters = parameters + size * move
        path.append(parameters)
        new_rss = np.sum((y - curve(x, *parameters)) ** 2)
        if abs(rss - new_rss) < 1e-12 * (1 + rss):
            rss = new_rss
            break
        rss = new_rss
    sigma = np.sqrt(rss / (len(y) - len(parameters)))
    se = sigma * np.sqrt(np.diag(np.linalg.inv(jacobian.T @ jacobian)))
    return {"parameters": parameters, "se": se, "sigma": sigma, "path": np.array(path)}

# %% [markdown]
# **How the fit works.** Near the current guess, the curve is almost a
# straight line in its parameters. The **Jacobian** $\mathbf J$ holds the
# slope of the curve in each parameter at each dose (we get it by nudging
# each parameter up and down by a tiny amount). One least-squares step on
# that straight line moves the parameters (eq. (49.2)):
#
# $$\boldsymbol\beta^{(t+1)} = \boldsymbol\beta^{(t)} + (\mathbf J^\top\mathbf J)^{-1}\mathbf J^\top\big(\mathbf y - f(\mathbf x, \boldsymbol\beta^{(t)})\big)$$
#
# where $f$ is the curve and $\mathbf y - f$ the current [residuals](../../../docs/terms/residual.md). It is
# the same idea as IRLS in Module 13, and at the end the [standard errors](../../../docs/terms/standard-error.md) come
# from $\hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$, as in Module 11 with
# $\mathbf J$ in place of $\mathbf X$. A sensible start matters: we start
# top and bottom at the largest and smallest responses, $EC_{50}$ at the
# middle dose, and the Hill slope at 1.

# %%
doses = np.repeat(10.0 ** np.arange(-2, 2.01, 4 / 7), 3)                # 8 doses x 3 wells
viability = four_parameter_logistic(doses, 8, 100, 0.3, 1.2) + rng.normal(0, 5, len(doses))
start = [viability.min(), viability.max(), np.median(np.log10(doses)), 1.0]
fit = gauss_newton(four_parameter_logistic, doses, viability, start)
reference, reference_cov = optimize.curve_fit(four_parameter_logistic, doses, viability, p0=start, method="trf")
course.show_table(pd.DataFrame({"Gauss-Newton": fit["parameters"], "SE": fit["se"],
                                "scipy curve_fit": reference, "scipy SE": np.sqrt(np.diag(reference_cov))},
                               index=["bottom", "top", "log10 EC50", "Hill slope"]), digits=4)
ec50 = estimation.Interval(10 ** fit["parameters"][2], 10 ** (fit["parameters"][2] - 1.96 * fit["se"][2]),
                           10 ** (fit["parameters"][2] + 1.96 * fit["se"][2]))
print(f"EC50 = {ec50} uM  (true 2.00);  Gauss-Newton steps: {len(fit['path']) - 1}")

grid = np.logspace(-2.3, 2.3, 200)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.scatter(doses, viability, s=14, color=plots.PALETTE["grey"], label="wells")
ax.plot(grid, four_parameter_logistic(grid, *fit["parameters"]), color=plots.PALETTE["blue"], linewidth=2, label="4PL fit")
ax.axvspan(ec50.low, ec50.high, color=plots.PALETTE["orange"], alpha=0.25, label="95% interval for EC50")
ax.axvline(ec50.estimate, color=plots.PALETTE["orange"])
ax.set_xscale("log")
ax.set_xlabel("dose (uM, log scale)")
ax.set_ylabel("viability (%)")
ax.set_title("A Hill curve: flat, a steep fall, flat")
ax.legend(fontsize=8)
course.show(fig, "dose_response")

# %% [markdown]
# `optimize.curve_fit(curve, x, y, p0=start, method="trf")` is scipy's
# nonlinear least squares; it returns the estimates and their [covariance](../../../docs/terms/covariance.md)
# matrix. **What you see.** Our Gauss-Newton loop and scipy agree to three
# decimals. The $EC_{50}$ interval is narrow because the doses span the whole
# fall of the curve. If all doses sat on the top plateau, the data would say
# almost nothing about $EC_{50}$, and the fit would struggle: dose range is
# part of the design. Sebaugh (2011) asks for at least two doses beyond the
# bend at each end of the curve.

# %% [markdown]
# ## 2. Comparing two drugs: replicate the experiment, not the well
#
# Is drug B more potent than drug A? The three wells at each dose come from
# the same plate, cells and day: they are **technical** replicates and show
# only pipetting noise. Plates on different days differ more (cell
# passage, reagent batch). The honest comparison repeats the whole
# experiment, here 4 times per drug, fits a curve to each run, and compares
# the 4 + 4 values of $\log_{10} EC_{50}$, which behave like ordinary
# measurements (Module 07, Module 14).

# %%
def one_run(true_log_ec50, rng):
    """One independent experiment: a day-to-day shift in log EC50, then 8 doses x 3 wells."""
    day_shift = rng.normal(0, 0.15)
    y = four_parameter_logistic(doses, 8, 100, true_log_ec50 + day_shift, 1.2) + rng.normal(0, 5, len(doses))
    return gauss_newton(four_parameter_logistic, doses, y, [y.min(), y.max(), 0.0, 1.0])

runs = {"drug A": [one_run(0.3, rng) for _ in range(4)], "drug B": [one_run(0.0, rng) for _ in range(4)]}
log_ec50 = {drug: np.array([r["parameters"][2] for r in fits_]) for drug, fits_ in runs.items()}
for drug, values in log_ec50.items():
    print(f"{drug}: log10 EC50 per run {np.round(values, 3)}")
welch = stats.ttest_ind(log_ec50["drug A"], log_ec50["drug B"], equal_var=False)
ratio = 10 ** (log_ec50["drug A"].mean() - log_ec50["drug B"].mean())
print(f"Welch t-test on log10 EC50 (4 runs per drug): p = {welch.pvalue:.4f};  EC50 ratio A/B = {ratio:.2f}")

fig, ax = plt.subplots(figsize=(7, 3.8))
for drug, colour in [("drug A", "blue"), ("drug B", "red")]:
    for k, run in enumerate(runs[drug]):
        ax.plot(grid, four_parameter_logistic(grid, *run["parameters"]), color=plots.PALETTE[colour], alpha=0.6,
                label=drug if k == 0 else None)
ax.set_xscale("log")
ax.set_xlabel("dose (uM, log scale)")
ax.set_ylabel("viability (%)")
ax.set_title("Four independent runs per drug")
ax.legend(fontsize=8)
course.show(fig, "two_drugs")

# %% [markdown]
# **What you see.** Each run gives its own curve, and the runs of the same
# drug differ from day to day. B's curves tend to sit to the left (its true
# $EC_{50}$ is half of A's), but with only 4 runs per drug the test is
# weak and the [p-value](../../../docs/terms/p-value.md) may or may not fall below 0.05: that is the honest
# uncertainty of 4 experiments. Treating all 96 wells as independent would
# make the comparison look far more certain than it is, because wells within
# a run share that run's shift (the [pseudoreplication](../../../docs/terms/pseudoreplication.md) of Foundations 1).
# More runs, not more wells, would make the comparison sharper.

# %% [markdown]
# ## 3. qPCR: efficiency and the $\Delta\Delta C_t$ method
#
# In qPCR the amount of product roughly doubles each cycle, and $C_t$ is
# the cycle at which it crosses a threshold. More starting template means
# an earlier crossing, so $C_t$ is a **log** of the amount, in base
# $(1 + E)$, where $E$ is the **efficiency** (the fraction by which product
# grows per cycle; $E = 1$ means perfect doubling). $E$ is measured with a
# dilution series, a **standard curve**: regress $C_t$ on $\log_{10}$ of the
# input amount (eq. (49.3)):
#
# $$C_t = a + s \log_{10}(\text{input}), \qquad E = 10^{-1/s} - 1$$
#
# where $s$ is the slope. Perfect doubling gives $s = -1/\log_{10} 2 =
# -3.32$.
#
# To compare a target gene between treated and control samples, subtract a
# reference gene's $C_t$ in each sample, then compare groups (Livak and
# Schmittgen 2001; eq. (49.4)):
#
# $$\Delta C_t = C_t^{\text{target}} - C_t^{\text{ref}}, \qquad \Delta\Delta C_t = \overline{\Delta C_t}_{\text{treated}} - \overline{\Delta C_t}_{\text{control}}, \qquad \text{fold change} = 2^{-\Delta\Delta C_t}$$
#
# The [fold change](../../../docs/terms/fold-change-and-log-fold-change.md) assumes both genes double perfectly. With measured
# efficiencies $E_t$ (target) and $E_r$ (reference) the **Pfaffl ratio**
# (Pfaffl 2001) is
#
# $$\text{ratio} = \frac{(1 + E_t)^{\Delta C_t^{\text{target}}(\text{control} - \text{treated})}}{(1 + E_r)^{\Delta C_t^{\text{ref}}(\text{control} - \text{treated})}}$$
#
# where each exponent is the mean $C_t$ of control minus the mean $C_t$ of
# treated, for that gene.

# %%
# Saved in the course library as biostat/assay.py
def qpcr_efficiency(log10_input, ct):
    """Slope of the standard curve and the efficiency E = 10^(-1/slope) - 1 (eq. (49.3))."""
    slope, intercept = np.polyfit(log10_input, ct, 1)
    return {"slope": slope, "efficiency": 10 ** (-1 / slope) - 1}

def delta_delta_ct(target_treated, reference_treated, target_control, reference_control):
    """Delta-delta Ct analysis on biological samples (eq. (49.4)). Each argument
    holds one Ct per biological sample (technical wells already averaged).
    Returns ddCt, its 95% interval from a Welch t-test on the dCt values, and
    the fold change 2^-ddCt with its interval."""
    dct_treated = np.asarray(target_treated) - np.asarray(reference_treated)
    dct_control = np.asarray(target_control) - np.asarray(reference_control)
    test = stats.ttest_ind(dct_treated, dct_control, equal_var=False)
    ddct = dct_treated.mean() - dct_control.mean()
    low, high = test.confidence_interval()
    return {"ddCt": ddct, "ddCt interval": (low, high), "p": test.pvalue,
            "fold change": 2 ** -ddct, "fold change interval": (2 ** -high, 2 ** -low)}

def pfaffl_ratio(efficiency_target, efficiency_reference, delta_target, delta_reference):
    """Efficiency-corrected expression ratio (eq. (49.4)); each delta is the mean
    Ct of control minus the mean Ct of treated for that gene."""
    return (1 + efficiency_target) ** delta_target / (1 + efficiency_reference) ** delta_reference

# %% [markdown]
# `np.polyfit(x, y, 1)` fits a straight line and returns the slope and
# intercept. `test.confidence_interval()` gives the interval for the
# difference in means that goes with the [t-test](../../../docs/terms/t-test.md). A standard curve for the
# target gene (5 tenfold dilutions, 3 wells each, true efficiency 0.92):

# %%
log10_input = np.repeat(np.arange(5.0), 3)
standard_ct = 35 - log10_input / np.log10(1.92) + rng.normal(0, 0.15, len(log10_input))
target_curve = qpcr_efficiency(log10_input, standard_ct)
print(f"standard curve slope {target_curve['slope']:.3f} (perfect doubling: -3.32);  "
      f"efficiency {target_curve['efficiency']:.3f}")

# Four control and four treated mice, 3 technical wells per gene and mouse.
# The treatment raises the target 3-fold; each mouse has its own expression level.
def mouse_wells(n_mice, fold, efficiency, rng):
    mouse_level = rng.normal(0, 0.35, n_mice)                       # biological variation, in log2 units
    reference = 20 + rng.normal(0, 0.3, n_mice)                      # reference gene Ct per mouse
    target = 26 - (mouse_level + np.log2(fold)) / np.log2(1 + efficiency)
    wells = lambda ct: ct[:, None] + rng.normal(0, 0.12, (n_mice, 3))   # 3 technical wells each
    return wells(target), wells(reference)

target_control, reference_control = mouse_wells(4, 1.0, 0.92, rng)
target_treated, reference_treated = mouse_wells(4, 3.0, 0.92, rng)
by_mouse = delta_delta_ct(target_treated.mean(axis=1), reference_treated.mean(axis=1),
                          target_control.mean(axis=1), reference_control.mean(axis=1))
by_well = delta_delta_ct(target_treated.ravel(), reference_treated.ravel(),
                         target_control.ravel(), reference_control.ravel())
print(f"per mouse (n = 4 + 4):  fold change {by_mouse['fold change']:.2f} "
      f"({by_mouse['fold change interval'][0]:.2f} to {by_mouse['fold change interval'][1]:.2f}), p = {by_mouse['p']:.4f}")
print(f"per well  (n = 12 + 12, wrong): fold change {by_well['fold change']:.2f} "
      f"({by_well['fold change interval'][0]:.2f} to {by_well['fold change interval'][1]:.2f}), p = {by_well['p']:.2g}")
delta_target = target_control.mean() - target_treated.mean()
delta_reference = reference_control.mean() - reference_treated.mean()
print(f"Pfaffl ratio with the measured efficiency: {pfaffl_ratio(target_curve['efficiency'], 1.0, delta_target, delta_reference):.2f}"
      f"  (the delta-delta-Ct fold change assumes E = 1)")

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.scatter(log10_input, standard_ct, s=14, color=plots.PALETTE["grey"])
left.plot([0, 4], np.polyval(np.polyfit(log10_input, standard_ct, 1), [0, 4]), color=plots.PALETTE["blue"])
left.set_xlabel("log10 input amount")
left.set_ylabel("Ct")
left.set_title(f"Standard curve: slope {target_curve['slope']:.2f}, efficiency {target_curve['efficiency']:.2f}")
dct = {"control": (target_control - reference_control), "treated": (target_treated - reference_treated)}
for k, (group, values) in enumerate(dct.items()):
    for mouse in range(4):
        right.scatter(np.full(3, k + 0.1 * (mouse - 1.5)), values[mouse], s=10, color=plots.PALETTE["grey"])
        right.scatter(k + 0.1 * (mouse - 1.5), values[mouse].mean(), s=60, color=plots.PALETTE["blue" if k == 0 else "red"],
                      edgecolor="black")
right.set_xticks([0, 1], labels=list(dct))
right.set_ylabel("dCt (target minus reference)")
right.set_title("Wells (small) cluster tightly within each mouse (large)")
course.show(fig, "qpcr")

# %% [markdown]
# **What you see.** The standard curve's slope is flatter than -3.32, so the
# efficiency is below 1. Right: the 3 wells of a mouse sit almost on top of
# each other, while mice differ much more. The correct analysis has 4 + 4
# samples; analysing 12 + 12 wells as if independent gives the same fold
# change but a far narrower interval and a much smaller p-value, which are
# false. (The MIQE guidelines, Bustin et al. 2009, list what a qPCR paper must
# report, so that readers can judge such choices.) A lower $\Delta C_t$ means
# more target, which is why the fold change is $2^{-\Delta\Delta C_t}$.
# Correcting for the real efficiency changes the fold change: with $E = 0.92$
# each cycle is worth less than a doubling, so the Pfaffl ratio is smaller
# than $2^{-\Delta\Delta C_t}$. Both still carry the sampling noise of 4 mice
# per group, which is why neither lands exactly on the true fold change of 3.

# %% [markdown]
# ### Example 1: Efficiency from a slope
#
# **Goal.** A standard curve has slope -3.6. What is the efficiency, and by
# how much does a $\Delta\Delta C_t$ of -2 overstate the fold change if
# perfect doubling is assumed?

# %%
efficiency = 10 ** (-1 / -3.6) - 1
print(f"efficiency {efficiency:.3f};  fold change assuming doubling {2 ** 2:.2f}, "
      f"with the real efficiency {(1 + efficiency) ** 2:.2f}")

# %% [markdown]
# **What you see.** An efficiency of about 0.90, and a fold change of 3.59
# instead of 4.
#
# **Why.** Each cycle multiplies the product by $1 + E$, so two cycles of
# difference mean a ratio of $(1 + E)^2$, not $2^2$.

# %% [markdown]
# ## 4. Derived variables carry the errors of their inputs
#
# Clinical studies often analyse quantities computed from other
# measurements. Two common ones:
#
# - **Friedewald LDL** (mg/dL):
#   $\text{LDL} = \text{TC} - \text{HDL} - \text{TG}/5$, from total
#   cholesterol, HDL cholesterol and triglycerides. TG/5 estimates VLDL
#   cholesterol (Friedewald et al. 1972). The formula is meant for TG below
#   400 mg/dL, and the fixed 5 is already a poor fit at lower TG (Martin et
#   al. 2013).
# - **HOMA-IR**: glucose (mmol/L) $\times$ insulin (uU/mL) $/ 22.5$ (Matthews
#   et al. 1985 introduced the HOMA model).
#
# Each input has measurement error. The delta method (eq. (5.10)) says how
# much reaches the result (eq. (49.5)):
#
# $$\operatorname{Var}(\text{LDL}) \approx \sigma^2_{TC} + \sigma^2_{HDL} + \tfrac{1}{25}\sigma^2_{TG}, \qquad \text{CV}^2(\text{HOMA-IR}) \approx \text{CV}^2_{\text{glucose}} + \text{CV}^2_{\text{insulin}}$$
#
# where the $\sigma$ are the measurement SDs of the inputs (independent
# errors assumed) and CV is the [coefficient of variation](../../../docs/terms/coefficient-of-variation.md), SD divided by the
# mean. A sum or difference adds [variances](../../../docs/terms/variance.md); a product or ratio adds squared
# relative errors. Because LDL is a *difference*, its error is large
# relative to its value. We check both formulas against a Monte Carlo
# simulation: perturb the inputs many times and look at the spread of the
# result.

# %%
# Saved in the course library as biostat/estimation.py
def delta_method_sd(function, values, sds, step=1e-6):
    """SD of function(values) when each input has an independent error with the
    given SD, by the delta method (eq. (5.10)), with a numerical gradient."""
    values = np.asarray(values, dtype=float)
    gradient = np.array([(function(values + e * step) - function(values - e * step)) / (2 * step)
                         for e in np.eye(len(values))])
    return np.sqrt(np.sum((gradient * np.asarray(sds)) ** 2))

# %%
friedewald = lambda v: v[0] - v[1] - v[2] / 5            # TC, HDL, TG
homa_ir = lambda v: v[0] * v[1] / 22.5                    # glucose, insulin
cases = [("Friedewald LDL", friedewald, [200.0, 50.0, 150.0], [6.0, 3.0, 9.0]),
         ("HOMA-IR", homa_ir, [5.5, 12.0], [0.15, 1.2])]
rows = []
for name, function, values, sds in cases:
    draws = np.array([function(np.asarray(values) + rng.normal(0, sds)) for _ in range(20000)])
    rows.append({"variable": name, "value": function(np.asarray(values)),
                 "delta-method SD": delta_method_sd(function, values, sds), "Monte Carlo SD": draws.std(ddof=1)})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# `lambda v: ...` defines a small function on the spot; `v[0]`, `v[1]`, ... are
# its inputs in order. **What you see.** The delta method and the simulation
# agree. LDL's SD is larger than that of HDL or TG/5 alone, because the
# variances add. HOMA-IR's relative error is about
# $\sqrt{0.027^2 + 0.10^2} \approx 0.10$, driven almost entirely by insulin,
# the noisier input. Separately, a formula with a fixed ratio such as TG/5
# carries a *[bias](../../../docs/terms/bias.md)* where its assumption fails (high TG), which no amount of
# repeat measurement removes; in 1.35 million lipid profiles the true ratio
# varied a lot, and when Friedewald LDL was below 70 mg/dL, direct measurement
# agreed in only 40% of samples with TG of 200 to 399 mg/dL (Martin et al.
# 2013).

# %% [markdown]
# ### Example 2: The error of LDL relative to its size
#
# **Goal.** With the same measurement SDs as in section 4, compare the CV of
# LDL when TC = 200, HDL = 50, TG = 150 with a patient whose TC = 150,
# HDL = 70, TG = 150.

# %%
for values in ([200.0, 50.0, 150.0], [150.0, 70.0, 150.0]):
    ldl = friedewald(np.asarray(values))
    print(f"TC {values[0]:.0f}, HDL {values[1]:.0f}: LDL = {ldl:.0f}, SD = {delta_method_sd(friedewald, values, [6.0, 3.0, 9.0]):.1f}, "
          f"CV = {delta_method_sd(friedewald, values, [6.0, 3.0, 9.0]) / ldl:.1%}")

# %% [markdown]
# **What you see.** The SD is the same (about 7 mg/dL), but the CV of the
# lower LDL is more than twice as large.
#
# **Why.** A difference keeps the absolute errors of its inputs while its own
# value shrinks, so its relative error grows. Derived variables near zero
# are the noisiest.

# %% [markdown]
# ## 5. A predicted value used as a predictor
#
# Some studies predict a quantity they did not measure, then use the
# prediction in a second model. GrimAge, for example, predicts plasma proteins
# from methylation and then uses the predictions in a survival model (Lu et
# al. 2019). The second model treats the predictions as if they were measured
# exactly. Two things go wrong (eq. (49.6)):
#
# $$\mathbb E[\hat\beta_{\text{surrogate}}] \approx \beta \cdot \frac{\operatorname{Cov}(P, \hat S)}{\operatorname{Var}(\hat S)}$$
#
# where $P$ is the true protein, $\hat S$ its prediction and $\beta$ the true
# effect of $P$ on the outcome. If the stage-one weights were fitted on a
# small training set, $\hat S$ carries extra noise from those weights,
# $\operatorname{Var}(\hat S)$ grows faster than its covariance with $P$, and
# the slope shrinks toward zero (the regression dilution of Topic 37). Second,
# the naive standard error ignores that the weights themselves were estimated.
# A **two-stage bootstrap** resamples both cohorts and refits both stages, so
# the standard error includes both sources. Szpiro et al. (2011) study the
# same problem for predicted air pollution, and also use a bootstrap.

# %%
def two_stage(train_cpgs, train_protein, main_cpgs, main_outcome):
    """Stage 1: predict the protein from CpGs (least squares). Stage 2: regress
    the outcome on the prediction. Returns the stage-2 slope and its naive SE."""
    X_train = np.column_stack([np.ones(len(train_protein)), train_cpgs])
    weights = np.linalg.lstsq(X_train, train_protein, rcond=None)[0]
    surrogate = np.column_stack([np.ones(len(main_outcome)), main_cpgs]) @ weights
    second = models.LinearModel(np.column_stack([np.ones(len(main_outcome)), surrogate]), main_outcome,
                                ["intercept", "surrogate"])
    return second.coef[1], second.se[1]

n_cpgs, true_weights = 20, rng.normal(0, 0.3, 20)
def cohort(n, rng):
    cpgs = rng.normal(0, 1, (n, n_cpgs))
    protein = cpgs @ true_weights + rng.normal(0, 1, n)
    outcome = 0.5 * protein + rng.normal(0, 1, n)
    return cpgs, protein, outcome

train_cpgs, train_protein, _ = cohort(60, rng)              # small training cohort: protein measured
main_cpgs, main_protein, main_outcome = cohort(400, rng)     # main cohort: protein not measured
slope, naive_se = two_stage(train_cpgs, train_protein, main_cpgs, main_outcome)
measured = models.LinearModel(np.column_stack([np.ones(400), main_protein]), main_outcome, ["intercept", "protein"])
bootstrap_slopes = []
for _ in range(500):
    t = rng.integers(0, 60, 60)
    m = rng.integers(0, 400, 400)
    bootstrap_slopes.append(two_stage(train_cpgs[t], train_protein[t], main_cpgs[m], main_outcome[m])[0])
print(f"true effect 0.50;  using the measured protein: {measured.coef[1]:.3f} (SE {measured.se[1]:.3f})")
print(f"using the predicted protein: {slope:.3f};  naive SE {naive_se:.3f};  two-stage bootstrap SE "
      f"{np.std(bootstrap_slopes, ddof=1):.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.hist(bootstrap_slopes, bins=30, color=plots.PALETTE["light"], label="two-stage bootstrap")
ax.axvline(0.5, color="black", linestyle="--", label="true effect")
ax.axvline(slope, color=plots.PALETTE["red"], label="estimate from the prediction")
ax.axvspan(slope - 1.96 * naive_se, slope + 1.96 * naive_se, color=plots.PALETTE["red"], alpha=0.15,
           label="naive 95% interval")
ax.set_xlabel("slope of the outcome on the predicted protein")
ax.set_ylabel("bootstrap samples")
ax.set_title("Shrunken slope, and more uncertainty than the naive SE")
ax.legend(fontsize=8)
course.show(fig, "generated_regressor")

# %% [markdown]
# `rng.integers(0, 60, 60)` draws 60 row numbers with replacement: one
# bootstrap sample of the training cohort. **What you see.** With the
# measured protein the slope is close to the true 0.5. With the prediction
# from a 60-person training set it is clearly smaller, and the bootstrap
# spread (which redoes the prediction each time) is wider than the naive
# interval. Report effects of predicted variables with both caveats, and
# get their uncertainty from a procedure that repeats both stages.

# %% [markdown]
# ## What to take away
#
# 1. Fit dose-response data with the 4PL curve; estimate $\log EC_{50}$, and
#    make sure the doses cover the whole fall.
# 2. Nonlinear least squares is a loop of linear least-squares steps
#    (Gauss-Newton), with standard errors from $\hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$.
# 3. Compare potency across independent experiments, not wells.
# 4. In qPCR, average technical wells, test $\Delta C_t$ across biological
#    samples, and correct for efficiency when it is not close to 1.
# 5. A derived variable carries the errors of its inputs: variances add for
#    sums, squared CVs for products.
# 6. A predicted variable used as a predictor gives a shrunken slope and a
#    too-small naive SE; bootstrap both stages.
#
# ## Sources
#
# - Bustin SA, et al. (2009). The MIQE guidelines: minimum information for publication of quantitative real-time PCR experiments. *Clinical Chemistry* 55(4):611-622. [doi](https://doi.org/10.1373/clinchem.2008.112797)
# - Friedewald WT, Levy RI, Fredrickson DS (1972). Estimation of the concentration of low-density lipoprotein cholesterol in plasma, without use of the preparative ultracentrifuge. *Clinical Chemistry* 18(6):499-502. [doi](https://doi.org/10.1093/clinchem/18.6.499)
# - Livak KJ, Schmittgen TD (2001). Analysis of relative gene expression data using real-time quantitative PCR and the 2(-Delta Delta C(T)) method. *Methods* 25(4):402-408. [doi](https://doi.org/10.1006/meth.2001.1262)
# - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
# - Martin SS, et al. (2013). Comparison of a novel method vs the Friedewald equation for estimating low-density lipoprotein cholesterol levels from the standard lipid profile. *JAMA* 310(19):2061-2068. [doi](https://doi.org/10.1001/jama.2013.280532)
# - Matthews DR, et al. (1985). Homeostasis model assessment: insulin resistance and beta-cell function from fasting plasma glucose and insulin concentrations in man. *Diabetologia* 28(7):412-419. [doi](https://doi.org/10.1007/BF00280883)
# - Pfaffl MW (2001). A new mathematical model for relative quantification in real-time RT-PCR. *Nucleic Acids Research* 29(9):e45. [doi](https://doi.org/10.1093/nar/29.9.e45)
# - Ritz C, Baty F, Streibig JC, Gerhard D (2015). Dose-response analysis using R. *PLoS ONE* 10(12):e0146021. [doi](https://doi.org/10.1371/journal.pone.0146021)
# - Sebaugh JL (2011). Guidelines for accurate EC50/IC50 estimation. *Pharmaceutical Statistics* 10(2):128-134. [doi](https://doi.org/10.1002/pst.426)
# - Szpiro AA, Sheppard L, Lumley T (2011). Efficient measurement error correction with spatially misaligned data. *Biostatistics* 12(4):610-623. [doi](https://doi.org/10.1093/biostatistics/kxq083)
#
# **Next:** [Module 50 Time, rhythms and hidden states](50_time_series_and_hidden_states.ipynb).
