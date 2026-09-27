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
# # Applied 45: Longitudinal and time-varying causal inference
#
# **Curriculum link:** `stats.md` -> Topic 45, equations (45.1)-(45.4)
# ([Topic 45](../../../stats.md#topic-45-longitudinal-and-time-varying-causal-inference))
# **Core modules used:** 14 (repeated measures), 28a (survival), 32 (IPTW), 28b ([immortal time](../../../glossary.md#selection-bias-and-immortal-time))
#
# **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.ipynb).
#
# **The question.** Treatment is given in two rounds. A biomarker measured
# between them is changed by the first treatment and drives the decision about
# the second. What is the effect of treatment on the outcome?
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | time-varying [confounding](../../../glossary.md#confounder), eq. (45.1) | simulating a treatment history |
# | why regression with or without the biomarker fails | two regressions, two different biases |
# | marginal structural models with stabilised weights, eq. (45.2)-(45.3) | logistic models for treatment; weighted [least squares](../../../glossary.md#least-squares) |
# | weight diagnostics and positivity | effective sample size; truncation |
# | multi-state transition intensities, eq. (45.4) | (described) |
#
# **Where this fits.** Module 32's causal tools assumed a single treatment
# decision. Here treatment and confounders change over time (Module 28a),
# which needs the g-methods of this module.
#
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show`, and the fill-in
# tools `___`, `exercise` and `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("45_longitudinal_causal")
rng = np.random.default_rng(45)

# %% [markdown]
# ## 1. The structure that breaks ordinary adjustment
#
# Eq. (45.1): $A_0 \to L_1 \to A_1 \to Y$, $L_1 \to Y$, $A_0 \to Y$, where
# $A_0$ and $A_1$ are the two treatments, $L_1$ the biomarker in between and
# $Y$ the outcome. $L_1$ is a **[mediator](../../../glossary.md#mediator)** of $A_0$'s effect and a
# **confounder** of $A_1$'s effect at the same time.
#
# **What this cell does.** Draws the diagram, then simulates 5,000 patients:
# $A_0$ random; $L_1 = 0.8A_0 + \text{noise}$; $A_1$ more likely when $L_1$ is
# high; $Y = 0.2A_0 + 1.0A_1 + 1.0L_1 + \text{noise}$. Each treatment's total
# effect on $Y$ is therefore 1.0 ($0.2 + 0.8\times1.0$ for $A_0$).
# **Output:** a figure.

# %%
pos = {"A0": (0, 0), "L1": (1, 1), "A1": (2, 0), "Y": (3, 1)}
edges = [("A0", "L1"), ("L1", "A1"), ("A1", "Y"), ("L1", "Y"), ("A0", "A1"), ("A0", "Y")]
fig, ax = plt.subplots(figsize=(6.5, 2.8))
for a, b in edges:
    ax.annotate("", xy=pos[b], xytext=pos[a], arrowprops=dict(arrowstyle="-|>", lw=1.4, shrinkA=16, shrinkB=16,
                connectionstyle="arc3,rad=-0.25" if (a, b) == ("A0", "Y") else "arc3"))
for k, (x, y_) in pos.items():
    ax.text(x, y_, k, ha="center", va="center", fontsize=13, bbox=dict(boxstyle="circle", fc="white", ec=COLORS["orange"] if k == "L1" else COLORS["blue"]))
ax.set_xlim(-0.4, 3.4); ax.set_ylim(-0.9, 1.5); ax.axis("off"); ax.set_title("L1 is both mediator (of A0) and confounder (of A1)")
show(fig, "dag")
n = 5000
def simulate(n_, conf=1.0, u_strength=0.0):
    A0 = rng.binomial(1, 0.5, n_); L1 = 0.8 * A0 + rng.normal(size=n_); U = rng.normal(size=n_)
    A1 = rng.binomial(1, 1 / (1 + np.exp(-(-0.4 + conf * L1 + u_strength * U))))
    Y = 0.2 * A0 + 1.0 * A1 + 1.0 * L1 + u_strength * U + rng.normal(size=n_)
    return A0, L1, A1, Y
A0, L1, A1, Y = simulate(n)

# %% [markdown]
# ## 2. Why no single regression works
#
# **What this cell does.** Fits $Y \sim A_0 + A_1$ and
# $Y \sim A_0 + A_1 + L_1$ and compares both coefficients with the truth
# (1.0 each). **Output:** a table.

# %%
X_un = sm.add_constant(np.column_stack([A0, A1])); X_adj = sm.add_constant(np.column_stack([A0, A1, L1]))
fits = {"Y ~ A0 + A1 (ignore L1)": sm.OLS(Y, X_un).fit().params[1:3], "Y ~ A0 + A1 + L1 (adjust)": sm.OLS(Y, X_adj).fit().params[1:3]}
show_table(pd.DataFrame(fits, index=["effect of A0 (truth 1.0)", "effect of A1 (truth 1.0)"]).T)

# %% [markdown]
# **What you see.** Ignoring $L_1$ overstates $A_1$ (patients with high $L_1$
# get $A_1$ and have high $Y$ anyway) and also distorts $A_0$. Adjusting for
# $L_1$ fixes $A_1$ but blocks the part of $A_0$'s effect that runs through
# $L_1$, leaving only its direct 0.2. Both answers are wrong, in different
# directions.
#
# %% [markdown]
# **What this cell does.** Draws the two regression estimates of each
# treatment effect next to the truth (1.0). **Output:** a figure.

# %%
tabf = pd.DataFrame(fits, index=["A0", "A1"]).T
fig, ax = plt.subplots(figsize=(6.5, 3.2)); xp = np.arange(2)
for j, (lab, col) in enumerate(zip(tabf.index, ["orange", "purple"])):
    ax.bar(xp + (j - 0.5) * 0.35, tabf.loc[lab], 0.35, color=COLORS[col], label=lab)
ax.axhline(1.0, ls="--", color="black", label="truth"); ax.set_xticks(xp, ["effect of A0", "effect of A1"])
ax.set_ylabel("estimate"); ax.legend(fontsize=8); ax.set_title("Each regression gets one effect wrong")
show(fig, "two_regressions")

# %% [markdown]
# **What you see.** Ignoring $L_1$ biases the effect of $A_1$ upwards;
# adjusting for $L_1$ cuts the effect of $A_0$ down to its direct part (0.2).
# No single regression gets both right.
#
# ## 3. A marginal structural model fitted by weighting
#
# The MSM (eq. (45.2)) models the counterfactual mean under a treatment
# history $\bar a = (a_0, a_1)$: $\mathbb E[Y^{\bar a}] = \beta_0 + \beta_1\operatorname{cum}(\bar a)$,
# where $\operatorname{cum}(\bar a) = a_0 + a_1$. It is fitted by weighting
# each patient with the stabilised weight (eq. (45.3))
#
# $$SW_i = \prod_{t=0}^{T}\frac{\Pr(A_t = a_{it}\mid\bar A_{t-1})}{\Pr(A_t = a_{it}\mid\bar A_{t-1},\bar L_t)}$$
#
# where $a_{it}$ is the treatment patient $i$ actually received at time $t$,
# $\bar A_{t-1}$ the earlier treatments and $\bar L_t$ the confounder history.
# Here $A_0$ is [randomised](../../../glossary.md#randomisation), so only the $t = 1$ factor matters. The weighting
# removes the $L_1 \to A_1$ arrow without conditioning on $L_1$.
#
# **What this cell does.** Fits the two logistic models for $A_1$, forms the
# weights, fits weighted least squares of $Y$ on $A_0$ and $A_1$, and compares
# all three approaches. **Output:** a figure.

# %%
def sw_weights(A0_, L1_, A1_):
    num = sm.GLM(A1_, sm.add_constant(A0_), family=sm.families.Binomial()).fit().predict()
    den = sm.GLM(A1_, sm.add_constant(np.column_stack([A0_, L1_])), family=sm.families.Binomial()).fit().predict()
    return np.where(A1_ == 1, num / den, (1 - num) / (1 - den))                  # (45.3), t = 1 factor
def msm(A0_, L1_, A1_, Y_):
    w = sw_weights(A0_, L1_, A1_)
    return sm.WLS(Y_, sm.add_constant(np.column_stack([A0_, A1_])), weights=w).fit().params[1:3], w
est_msm, w = msm(A0, L1, A1, Y)
tab = pd.DataFrame({**fits, "MSM with stabilised weights": est_msm}, index=["A0", "A1"]).T
fig, ax = plt.subplots(figsize=(7, 3.4))
yy = np.arange(len(tab))
ax.scatter(tab["A0"], yy - 0.1, color=COLORS["blue"], s=50, label="effect of A0"); ax.scatter(tab["A1"], yy + 0.1, color=COLORS["red"], marker="s", s=50, label="effect of A1")
ax.axvline(1.0, ls="--", color="black"); ax.set_yticks(yy, tab.index); ax.invert_yaxis(); ax.set_xlabel("estimated effect (truth 1.0 for both)")
ax.legend(fontsize=8); ax.set_title("Only the weighted MSM recovers both effects")
show(fig, "msm")

# %% [markdown]
# **What you see.** The MSM estimates both effects near 1.0: weighting built a
# pseudo-population in which $L_1$ no longer predicts $A_1$, so $A_1$ is
# unconfounded while $L_1$'s role as a mediator of $A_0$ is untouched.
#
# ## 4. The weights are the weak point
#
# Weights multiply over time and explode when some patients were very unlikely
# to receive the treatment they got (near-violations of **positivity**). The
# effective sample size $(\sum w_i)^2/\sum w_i^2$ shows how much information
# survives.
#
# **What this cell does.** Increases how strongly $L_1$ drives $A_1$ and, 200
# times each, fits the MSM with and without truncating weights at their 1st and
# 99th percentiles; plots the spread of the $A_1$ estimate and the effective
# sample size. **Output:** a two-panel figure.

# %%
confs = [0.5, 1.0, 2.0, 3.0, 4.0]
res = []
for c_ in confs:
    ests, ests_t, ess = [], [], []
    for _ in range(200):
        a0, l1, a1, y_ = simulate(1000, conf=c_); w_ = sw_weights(a0, l1, a1)
        wt = np.clip(w_, *np.quantile(w_, [0.01, 0.99]))
        X_ = sm.add_constant(np.column_stack([a0, a1]))
        ests.append(sm.WLS(y_, X_, weights=w_).fit().params[2]); ests_t.append(sm.WLS(y_, X_, weights=wt).fit().params[2])
        ess.append(w_.sum() ** 2 / (w_ ** 2).sum())
    res.append([np.std(ests), np.mean(ests) - 1, np.std(ests_t), np.mean(ests_t) - 1, np.mean(ess)])
res = np.array(res)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.plot(confs, res[:, 0], "o-", color=COLORS["red"], label="SD, raw weights"); ax1.plot(confs, res[:, 2], "s-", color=COLORS["blue"], label="SD, truncated 1%/99%")
ax1.plot(confs, np.abs(res[:, 3]), "s:", color=COLORS["blue"], label="|bias|, truncated")
ax1.set_xlabel("strength of L1 -> A1"); ax1.set_ylabel("A1 estimate (n = 1,000)"); ax1.legend(fontsize=8); ax1.set_title("Stronger confounding, unstable weights")
ax2.plot(confs, res[:, 4], "o-", color=COLORS["purple"]); ax2.set_xlabel("strength of L1 -> A1"); ax2.set_ylabel("effective sample size (of 1,000)")
ax2.set_title("Information lost to weighting")
show(fig, "weights")

# %% [markdown]
# **What you see.** As $L_1$ determines $A_1$ more strongly, some patients get
# huge weights, the effective sample size collapses and the estimate becomes
# unstable. Truncation reduces the [variance](../../../glossary.md#variance) but introduces [bias](../../../glossary.md#bias). Always report
# the weight distribution and any truncation rule.
#
# ## 5. Multi-state models
#
# When patients move between states (healthy, relapse, death), the
# transition intensity (eq. (45.4)) is
# $\lambda_{gh}(t) = \lim_{\Delta\to0}\Pr(X_{t+\Delta} = h\mid X_t = g)/\Delta$,
# the [hazard](../../../glossary.md#hazard-and-hazard-ratio) of moving from state $g$ to state $h$, with $X_t$ the state at
# time $t$. [Competing risks](../../../glossary.md#competing-risks) (Topic 28) is the special case without recovery;
# the Aalen-Johansen [estimator](../../../glossary.md#estimator) generalises [Kaplan-Meier](../../../glossary.md#kaplan-meier-curve). A [covariate](../../../glossary.md#covariate) that
# changes state after baseline must enter as time-dependent (Applied 28b):
# the same immortal-time logic applies.
#
# %% [markdown]
# **What this cell does.** Draws a three-state model (healthy, relapse, death)
# with the transition intensities $\lambda_{gh}$ on the arrows. **Output:** a
# diagram.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3))
boxes = {"healthy": (0, 1), "relapse": (2, 1), "death": (1, 0)}
for a, b, lab, (lx, ly) in [("healthy", "relapse", "lambda_HR", (1, 1.1)), ("healthy", "death", "lambda_HD", (0.2, 0.45)),
                            ("relapse", "death", "lambda_RD", (1.8, 0.45))]:
    ax.annotate("", xy=boxes[b], xytext=boxes[a], arrowprops=dict(arrowstyle="-|>", lw=1.5, shrinkA=25, shrinkB=25))
    ax.text(lx, ly, lab, ha="center", fontsize=9, color=COLORS["red"])
for k, (x, y_) in boxes.items():
    ax.text(x, y_, k, ha="center", va="center", fontsize=11, bbox=dict(boxstyle="round", fc="white", ec=COLORS["blue"]))
ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.4, 1.4); ax.axis("off"); ax.set_title("Multi-state model: a hazard for each arrow")
show(fig, "multistate")

# %% [markdown]
# **What you see.** Each arrow has its own hazard. Competing risks is the
# special case with no way back and death blocking relapse; the Aalen-Johansen
# estimator turns the hazards into probabilities of being in each state over
# time.
#
# # Problems
#
# ## Problem 1: A stabilised weight by hand
#
# **Your task.** Given its $A_0$, a patient had probability 0.5 of receiving
# $A_1$ without considering $L_1$, and 0.8 given its $L_1$. Compute its weight
# if it received $A_1$, and if it did not (eq. (45.3)).
#
# **What you should see.** 0.625 and 2.5.

# %%
with exercise():
    p_num, p_den = 0.5, 0.8
    print(f"treated: SW = {p_num / p_den:.3f};  untreated: SW = {(1 - p_num) / (1 - ___):.2f}")
## SOLUTION (uncomment to check)
# p_num, p_den = 0.5, 0.8
# print(f"treated: SW = {p_num / p_den:.3f};  untreated: SW = {(1 - p_num) / (1 - p_den):.2f}")

# %% [markdown]
# **Explanation.** Untreated patients with a high $L_1$ are rare, so each
# stands in for 2.5 similar patients.
#
# ## Problem 2: The total effect of the first treatment
#
# **Your task.** In the simulation $A_0$ affects $Y$ directly by 0.2 and
# through $L_1$ by $0.8\times1.0$. Compute the total effect, and explain the
# adjusted-regression estimate of section 2.
#
# **What you should see.** 1.0; adjusting for $L_1$ keeps only the direct 0.2.

# %%
with exercise():
    direct, a0_to_l1, l1_to_y = 0.2, 0.8, 1.0
    print(f"total effect of A0 = {direct + a0_to_l1 * ___:.1f}")
## SOLUTION (uncomment to check)
# direct, a0_to_l1, l1_to_y = 0.2, 0.8, 1.0
# print(f"total effect of A0 = {direct + a0_to_l1 * l1_to_y:.1f}")

# %% [markdown]
# **Explanation.** This is the product-of-coefficients decomposition of
# Module 32 applied to the first treatment.
#
# ## Problem 3: Effective sample size
#
# **Your task.** Four patients have weights 1, 1, 1, 5. Compute
# $(\sum w)^2/\sum w^2$.
#
# **What you should see.** 2.29: four patients carry the information of about
# two.

# %%
with exercise():
    w3 = np.array([1.0, 1.0, 1.0, 5.0])
    print(f"ESS = {w3.sum() ** 2 / np.sum(w3 ** ___):.2f}")
## SOLUTION (uncomment to check)
# w3 = np.array([1.0, 1.0, 1.0, 5.0])
# print(f"ESS = {w3.sum() ** 2 / np.sum(w3 ** 2):.2f}")

# %% [markdown]
# **Explanation.** One heavily weighted patient dominates; report the ESS with
# any weighted analysis.
#
# ## What to take away
#
# 1. A covariate that is affected by earlier treatment and drives later
#    treatment makes ordinary adjustment fail either way.
# 2. Marginal structural models fitted by stabilised weights solve this
#    structural problem (not unmeasured confounding).
# 3. Report the weight distribution, effective sample size and truncation.
# 4. Variables that change after baseline enter as time-dependent.
#
# **Next:** [Applied 46](46_interpretation_and_foundation_models.ipynb).
