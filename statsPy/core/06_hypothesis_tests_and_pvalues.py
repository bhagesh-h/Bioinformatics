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
# # Module 06: Hypothesis tests and p-values
#
# **Curriculum link:** `stats.md` -> Topic 6, equations (6.1)-(6.7)
# ([Topic 6](../../../stats.md#topic-6-hypothesis-tests-and-p-values))
# **Assumes:** `05`, `F5`.
#
# **Next:** [Module 07 t-tests, rank tests and permutation](07_ttests_ranks_permutation.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [p-values](../../../glossary.md#p-value) are [uniform](../../../glossary.md#uniform-distribution) under the null, eqs. (6.1)-(6.2) | |
# | reading p-value [histograms](../../../glossary.md#histogram) | |
# | false-positive risk (PPV), eqs. (6.3)-(6.4) | |
# | Type S and Type M errors (the winner's curse), eq. (6.5) | |
# | one- vs [two-sided](../../../glossary.md#one-sided-and-two-sided-tests), eq. (6.5a) | `alternative="greater"` |
# | combining p-values: Fisher and Stouffer, eqs. (6.6)-(6.7) | `st.chi2.sf`, `st.norm.ppf` |
#
# **Where this fits.** Estimates with [standard errors](../../../glossary.md#standard-error) (Module 05) lead
# naturally to asking whether an effect could be zero: [test statistics](../../../glossary.md#test-statistic),
# p-values, and errors of type I and II. Module 07 applies this to the
# commonest comparison, two groups.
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

OUT = setup("06_hypothesis_tests_and_pvalues")
rng = np.random.default_rng(6)

# %% [markdown]
# ## 1. p-values are uniform under the null
#
# (eqs. (6.1)-(6.2)):
#
# $$p = \Pr\big(T \ge t_{\text{obs}} \mid H_0 \text{ and all model assumptions}\big), \qquad p \mid H_0 \sim \mathrm{Uniform}(0,1)$$
#
# where $T$ is the test statistic and $t_{\text{obs}}$ its observed value. The
# conditioning includes the **whole model** ([independence](../../../glossary.md#independence-of-observations), distribution): if any
# assumption fails, the histogram of null p-values is no longer flat.
#
# **What this cell does.** Produces four sets of 5,000 p-values: (A) valid tests
# of true nulls; (B) 20% real effects; (C) a test that ignores pairing
# (conservative); (D) a test that ignores [clustering](../../../glossary.md#clustering) (anti-conservative). It plots
# their histograms. **Output:** a four-panel figure.

# %%
def two_sample_p(shift=0.0, n=10):
    return st.ttest_ind(rng.normal(shift, 1, n), rng.normal(0, 1, n)).pvalue
pA = np.array([two_sample_p() for _ in range(5000)])
pB = np.array([two_sample_p(1.2 if rng.random() < 0.2 else 0) for _ in range(5000)])
pC = []                                                     # paired data analysed as unpaired
for _ in range(5000):
    base = rng.normal(0, 2, 10); pC.append(st.ttest_ind(base + rng.normal(0, 0.5, 10), base + rng.normal(0, 0.5, 10)).pvalue)
pD = []                                                     # 3 donors x 20 cells analysed as 60 cells
for _ in range(5000):
    x = np.repeat(rng.normal(0, 1, 3), 20) + rng.normal(0, 1, 60); y = np.repeat(rng.normal(0, 1, 3), 20) + rng.normal(0, 1, 60)
    pD.append(st.ttest_ind(x, y).pvalue)
fig, ax = plt.subplots(1, 4, figsize=(14, 3), sharey=True)
for a, p, t in zip(ax, [pA, pB, pC, pD], ["A: valid, all null", "B: 20% real effects", "C: pairing ignored", "D: clustering ignored"]):
    a.hist(p, bins=20, range=(0, 1), color=COLORS["blue"]); a.axhline(250, color="black", ls="--"); a.set_title(t); a.set_xlabel("p")
show(fig, "four_histograms")

# %% [markdown]
# **What you see.** A: flat. B: flat plus a spike near 0 (signal). C: too few
# small p-values (the test is conservative, because pairing was ignored and the
# [variance](../../../glossary.md#variance) overstated). D: too many small p-values everywhere (anti-conservative,
# [pseudoreplication](../../../glossary.md#pseudoreplication)). The shape diagnoses the analysis.
#
# ## 2. False-positive risk
#
# $\alpha$ controls $P(\text{significant} \mid H_0)$, not the chance a significant
# result is real. With a fraction $\pi$ of true hypotheses (eqs. (6.3)-(6.4)):
#
# $$\alpha = \Pr(\text{reject} \mid H_0), \quad \beta = \Pr(\text{fail to reject} \mid H_1), \qquad \mathrm{PPV} = \Pr(H_1 \mid \text{reject}) = \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}$$
#
# where PPV is the positive predictive value: the fraction of significant
# results that are true.
#
# **What this cell does.** Plots the PPV against [power](../../../glossary.md#power) for three [priors](../../../glossary.md#prior-and-posterior) $\pi$.

# %%
pw = np.linspace(0.05, 1, 100)
fig, ax = plt.subplots(figsize=(7, 3.6))
for pi_, c in [(0.01, "red"), (0.1, "orange"), (0.5, "blue")]:
    ax.plot(pw, pw * pi_ / (pw * pi_ + 0.05 * (1 - pi_)), color=COLORS[c], lw=2, label=f"prior pi = {pi_}")
ax.axvline(0.5, color=COLORS["grey"], ls=":")
ax.set_xlabel("power 1 - beta"); ax.set_ylabel("PPV: significant results that are real"); ax.legend()
ax.set_title("At pi = 0.1 and power 0.5, half the 'discoveries' are false (alpha = 0.05)")
show(fig, "ppv")

# %% [markdown]
# **What you see.** With plausible priors and low power, significance is weak
# evidence. Power (Module 09) and multiplicity (Module 08) are not bureaucracy.
#
# ## 3. Type S and Type M errors: the winner's curse
#
# (eq. (6.5)):
#
# $$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \mid |\hat\theta| > c\big), \qquad \text{Type M} = \frac{\mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big]}{|\theta|}$$
#
# where $\hat\theta$ is the estimate, $\theta$ the truth and $c = 1.96\,\mathrm{SE}$
# the significance threshold.
#
# **What this cell does.** For true effects of 0.25 to 3 SE, simulates 50,000
# estimates each and computes power, Type S and Type M among the significant
# ones. **Output:** a table and a figure.

# %%
rows = []
for theta in [0.25, 0.5, 1.0, 2.0, 3.0]:
    est = rng.normal(theta, 1, 50_000); sig = np.abs(est) > 1.96
    rows.append({"true effect (SE units)": theta, "power": sig.mean(),
                 "Type S": np.mean(est[sig] < 0), "Type M": np.abs(est[sig]).mean() / theta})
tsm = pd.DataFrame(rows)
show_table(tsm)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(tsm["power"], tsm["Type M"], "o-", color=COLORS["red"])
ax.axhline(1, color="black", ls="--"); ax.set_xlabel("power"); ax.set_ylabel("exaggeration (Type M)")
ax.set_title("Low power: significant estimates are inflated")
show(fig, "type_m")

# %% [markdown]
# **What you see.** At 7% power, significant estimates are about 7 times too
# large and a quarter have the wrong sign. Published effects from small studies
# shrink on replication for this reason alone.
#
# ## 4. One-sided vs two-sided
#
# (eq. (6.5a)):
#
# $$p_{\text{one-sided}} = \Pr_{H_0}(T \ge t_{\text{obs}}), \qquad p_{\text{two-sided}} = 2\min\{\Pr_{H_0}(T \ge t_{\text{obs}}),\ \Pr_{H_0}(T \le t_{\text{obs}})\}$$
#
# **What this cell does.** For an effect in the predicted direction and one in the
# opposite direction, computes both p-values. **Output:** a table.

# %%
x = rng.normal(0.8, 1, 12); y = rng.normal(0, 1, 12)
show_table(pd.DataFrame({"comparison": ["x - y (predicted direction)", "y - x (opposite direction)"],
                         "two-sided p": [st.ttest_ind(x, y).pvalue, st.ttest_ind(y, x).pvalue],
                         "one-sided p (greater)": [st.ttest_ind(x, y, alternative="greater").pvalue,
                                                   st.ttest_ind(y, x, alternative="greater").pvalue]}), digits=4)

# %% [markdown]
# **What you see.** In the predicted direction the one-sided p is half the
# two-sided one; in the opposite direction it is close to 1: a one-sided test
# cannot detect the unexpected. Choose the side before seeing the data.
#
# %% [markdown]
# **What this cell does.** Draws the null $t$ distribution (22 degrees of
# freedom) with the observed $t$, shading the tail area that each p-value adds
# up. **Output:** a two-panel figure.

# %%
t_obs = st.ttest_ind(x, y).statistic; tt_ = np.linspace(-5, 5, 400); dens = st.t.pdf(tt_, 22)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.2), sharey=True)
for ax, two, title in [(axs[0], False, f"one-sided: p = {st.t.sf(t_obs, 22):.4f}"), (axs[1], True, f"two-sided: p = {2 * st.t.sf(abs(t_obs), 22):.4f}")]:
    ax.plot(tt_, dens, color="black"); ax.fill_between(tt_, dens, where=tt_ >= abs(t_obs), color=COLORS["red"])
    if two:
        ax.fill_between(tt_, dens, where=tt_ <= -abs(t_obs), color=COLORS["red"])
    ax.axvline(t_obs, color=COLORS["blue"], ls="--"); ax.set_title(title); ax.set_xlabel("t")
axs[0].set_ylabel("density under H0")
show(fig, "one_two_sided")

# %% [markdown]
# **What you see.** The one-sided p-value is one red tail; the two-sided
# p-value adds the mirror-image tail, so it is twice as large. A one-sided
# test is only honest if the direction was fixed before seeing the data.
#
# ## 5. Combining independent p-values
#
# (eqs. (6.6)-(6.7)):
#
# $$X^2 = -2\sum_{k=1}^{K}\log p_k \sim \chi^2_{2K}, \qquad Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \quad w_k \propto \sqrt{n_k}$$
#
# where $p_k$ is the one-sided p-value of study $k$, $K$ the number of studies,
# $\Phi^{-1}$ the normal [quantile](../../../glossary.md#quantile) function and $n_k$ the study size.
#
# **What this cell does.** Combines five modest one-sided p-values both ways.

# %%
pk = np.array([0.08, 0.12, 0.04, 0.20, 0.09]); nk = np.array([20, 30, 25, 15, 40])
X2 = -2 * np.log(pk).sum(); p_fisher = st.chi2.sf(X2, 2 * len(pk))
w = np.sqrt(nk); Z = (w * st.norm.ppf(1 - pk)).sum() / np.sqrt((w ** 2).sum()); p_stouffer = st.norm.sf(Z)
print(f"Fisher:   X2 = {X2:.2f} on {2 * len(pk)} df, p = {p_fisher:.4f}")
print(f"Stouffer: Z = {Z:.2f}, p = {p_stouffer:.4f}")

# %% [markdown]
# **What you see.** None of the five is significant alone; together they are.
# Combined p-values test "no study has an effect"; they give no [effect size](../../../glossary.md#effect-size), and
# a [meta-analysis](../../../glossary.md#meta-analysis) (Module 38) is usually the better tool.
#
# %% [markdown]
# **What this cell does.** Plots each study's p-value and the two combined
# p-values on a $-\log_{10}$ scale, with the 0.05 line. **Output:** a figure.

# %%
labs = [f"study {i + 1}" for i in range(5)] + ["Fisher", "Stouffer"]
vals = np.r_[pk, p_fisher, p_stouffer]
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.bar(labs, -np.log10(vals), color=[COLORS["grey"]] * 5 + [COLORS["blue"], COLORS["purple"]])
ax.axhline(-np.log10(0.05), ls="--", color=COLORS["red"], label="p = 0.05"); ax.set_ylabel("-log10 p"); ax.legend(fontsize=8)
ax.set_title("Weak evidence from five studies adds up")
show(fig, "combine_p")

# %% [markdown]
# **What you see.** Only one study is below 0.05 on its own, but together they
# are clearly significant. The combined tests say something is non-null
# somewhere; they do not give an effect size.
#
# # Problems
#
# ## Problem 1: The false-positive risk by simulation
#
# **Your task.** Simulate 50,000 hypotheses, 10% true with effect 1 SE (power
# about 17% at $\alpha = 0.05$ two-sided). Among significant ones, what fraction
# are null? Compare with eq. (6.4).
#
# **What you should see.** About 0.73 null: most discoveries are false.

# %%
with exercise():
    true = rng.random(50_000) < ___
    est = rng.normal(np.where(true, 1.0, 0.0), 1)
    sig = np.abs(est) > ___
    power = np.mean(sig[true])
    formula = 1 - power * 0.1 / (power * 0.1 + 0.05 * 0.9)
    print(f"power {power:.3f};  null share among significant: simulated {np.mean(~true[sig]):.3f}, eq. (6.4) {formula:.3f}")
## SOLUTION (uncomment to check)
# true = rng.random(50_000) < 0.1
# est = rng.normal(np.where(true, 1.0, 0.0), 1)
# sig = np.abs(est) > 1.96
# power = np.mean(sig[true])
# formula = 1 - power * 0.1 / (power * 0.1 + 0.05 * 0.9)
# print(f"power {power:.3f};  null share among significant: simulated {np.mean(~true[sig]):.3f}, eq. (6.4) {formula:.3f}")

# %% [markdown]
# **Explanation.** The simulation and eq. (6.4) agree: with low power and a low
# prior, $p < 0.05$ mostly flags noise.
#
# ## Problem 2: Diagnose a histogram
#
# Histogram D above came from ignoring clustering. **Your task.** Compute the
# fraction of `pD` below 0.05 and the fraction above 0.5 (a valid null would give
# 0.05 and 0.5).
#
# **What you should see.** Far more than 5% below 0.05 and less than 50% above 0.5.

# %%
with exercise():
    print(f"P(p < 0.05) = {np.mean(pD < ___):.3f};  P(p > 0.5) = {np.mean(pD > ___):.3f}")
## SOLUTION (uncomment to check)
# pD = np.array(pD)
# print(f"P(p < 0.05) = {np.mean(pD < 0.05):.3f};  P(p > 0.5) = {np.mean(pD > 0.5):.3f}")

# %% [markdown]
# **Explanation.** The whole histogram is tilted toward 0: a broken null, not
# discovery. The fix is to test donors, not cells (Module 01).
#
# ## What to take away
#
# 1. Valid null p-values are uniform; the histogram diagnoses the analysis.
# 2. $\alpha$ is not the false-positive risk; that depends on prior and power.
# 3. Significant estimates from underpowered studies are exaggerated (Type M)
#    and sometimes of the wrong sign (Type S).
# 4. Sidedness is a design decision.
# 5. Combined p-values test a global null only.
#
# **Next:** [Module 07](07_ttests_ranks_permutation.ipynb).
