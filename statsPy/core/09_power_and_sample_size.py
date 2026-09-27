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
# # Module 09: Power, sample size, and design
#
# **Curriculum link:** `stats.md` -> Topic 9, equations (9.1)-(9.10)
# ([Topic 9](../../../stats.md#topic-9-power-sample-size-and-design-optimisation))
# **Assumes:** `06`, `07`, `08`, `01`.
#
# **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [power](../../../glossary.md#power) and sample size by formula, eqs. (9.1)-(9.4) | `st.norm.ppf`, `st.nct` |
# | why "observed power" is useless | |
# | pairing gains and [clustering](../../../glossary.md#clustering) losses, eqs. (9.5)-(9.6) | |
# | donors versus cells, eq. (9.7); depth versus replicates, eqs. (9.8)-(9.9) | |
# | power by simulation, eq. (9.10) | a simulation loop |
#
# **Where this fits.** Tests (Modules 06-08) can only find effects the design
# has power for. This module computes power and sample size, including
# clustered and count data, closing the testing arc. Module 10 turns from
# differences between groups to associations between variables.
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

OUT = setup("09_power_and_sample_size")
rng = np.random.default_rng(9)

# %% [markdown]
# ## 1. Power and sample size by formula
#
# For a difference $\delta$ with SD $\sigma$ and $n$ per group (eqs.
# (9.1)-(9.4)):
#
# $$1 - \beta \approx \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \qquad n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}} \approx \frac{16}{d^2}, \quad d = \frac{\delta}{\sigma}$$
#
# where $\Phi$ is the normal CDF, $z_q$ the normal $q$ [quantile](../../../glossary.md#quantile), $1 - \beta$ the
# power, $d$ Cohen's [effect size](../../../glossary.md#effect-size), and 16 the value of $2(1.96 + 0.84)^2$ for 80%
# power at $\alpha = 0.05$. The exact version uses the non-central [t distribution](../../../glossary.md#t-distribution)
# with non-centrality $\lambda = d\sqrt{n/2}$.
#
# **What this cell does.** Computes power curves against $n$ for $d$ = 0.5, 0.8
# and 1.2, by the normal formula and the exact non-central t, and prints the $n$
# for 80% power. **Output:** a table and a figure.

# %%
def power_normal(d, n, alpha=0.05):
    return st.norm.cdf(d / np.sqrt(2 / n) - st.norm.ppf(1 - alpha / 2))
def power_exact(d, n, alpha=0.05):
    nu = 2 * n - 2; crit = st.t.ppf(1 - alpha / 2, nu); lam = d * np.sqrt(n / 2)
    return st.nct.sf(crit, nu, lam) + st.nct.cdf(-crit, nu, lam)
ns = np.arange(3, 61)
rows = []
fig, ax = plt.subplots()
for d, c in [(0.5, "red"), (0.8, "orange"), (1.2, "blue")]:
    ax.plot(ns, power_exact(d, ns), color=COLORS[c], lw=2, label=f"d = {d}, exact t")
    ax.plot(ns, power_normal(d, ns), color=COLORS[c], ls=":", lw=1.5)
    n80 = ns[np.argmax(power_exact(d, ns) >= 0.8)]
    rows.append({"d": d, "16 / d^2": 16 / d ** 2, "formula (9.2)": 2 * (1.96 + 0.8416) ** 2 / d ** 2, "exact n for 80%": n80})
ax.axhline(0.8, color="black", ls="--"); ax.set_xlabel("n per group"); ax.set_ylabel("power"); ax.legend()
ax.set_title("Power curves (dotted: normal approximation)")
show_table(pd.DataFrame(rows))
show(fig, "power_curves")

# %% [markdown]
# **What you see.** A "large" effect ($d = 0.8$) needs about 26 per group for 80%
# power; $d = 0.5$ needs about 64. The normal formula underestimates $n$ by 1-2
# at small sizes. Typical biology ($n = 3$-6) only detects very large effects.
#
# ## 2. "Observed power" adds nothing
#
# Power computed from the observed effect is a fixed function of the [p-value](../../../glossary.md#p-value).
# **What this cell does.** Computes observed power for p-values from 0.001 to
# 0.5 and plots it. **Output:** a figure.

# %%
pv = np.linspace(0.001, 0.5, 100)
obs_power = st.norm.cdf(st.norm.ppf(1 - pv / 2) - 1.96) + st.norm.cdf(-st.norm.ppf(1 - pv / 2) - 1.96)
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.plot(pv, obs_power, color=COLORS["purple"], lw=2); ax.axvline(0.05, color="black", ls=":")
ax.set_xlabel("p-value"); ax.set_ylabel("'observed power'"); ax.set_title("p = 0.05 always gives observed power 0.5")
show(fig, "observed_power")

# %% [markdown]
# **What you see.** A one-to-one curve: observed power restates the p-value. Plan
# power before the experiment, from a scientifically meaningful effect.
#
# ## 3. Pairing gains, clustering losses
#
# (eqs. (9.5)-(9.6)):
#
# $$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2}, \qquad n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]$$
#
# where $r$ is the within-pair [correlation](../../../glossary.md#correlation), $m$ the cluster size and $\rho$ the
# [ICC](../../../glossary.md#intraclass-correlation).
#
# **What this cell does.** Tabulates the sample size for $d = 0.8$ under pairing
# (several $r$) and clustering (several $m$, $\rho = 0.05$).

# %%
base = 2 * (1.96 + 0.8416) ** 2 / 0.8 ** 2
show_table(pd.DataFrame({"design": [f"paired, r = {r}" for r in [0, 0.5, 0.8]] + [f"clustered, m = {m}, rho = 0.05" for m in [1, 10, 50]],
                         "units needed": [base * (1 - r) for r in [0, 0.5, 0.8]] + [base * (1 + (m - 1) * 0.05) for m in [1, 10, 50]]}), digits=1)

# %% [markdown]
# **What you see.** Pairing with $r = 0.8$ needs a fifth of the subjects;
# clusters of 50 with $\rho = 0.05$ need 3.45 times as many measurements as
# independent sampling.
#
# %% [markdown]
# **What this cell does.** Draws the number of units needed for 80% power
# under each design in the table. **Output:** a figure.

# %%
labs = [f"paired, r = {r}" for r in [0, 0.5, 0.8]] + [f"clustered, m = {m}" for m in [1, 10, 50]]
need = [base * (1 - r) for r in [0, 0.5, 0.8]] + [base * (1 + (m - 1) * 0.05) for m in [1, 10, 50]]
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.barh(labs, need, color=[COLORS["green"]] * 3 + [COLORS["orange"]] * 3); ax.invert_yaxis()
ax.axvline(base, ls="--", color="black", label="independent units"); ax.set_xlabel("units needed for 80% power"); ax.legend(fontsize=8)
ax.set_title("Pairing saves units; clustering costs them")
show(fig, "design_units")

# %% [markdown]
# **What you see.** A pairing correlation of 0.8 cuts the required units to a
# fifth; 50 correlated measurements per unit with $\rho = 0.05$ multiply them
# by 3.45.
#
# ## 4. More donors or more cells?
#
# With cost $n(c_{\text{donor}} + m\,c_{\text{cell}})$, the [variance](../../../glossary.md#variance)
# $\sigma_b^2/n + \sigma_e^2/(nm)$ is smallest at (eq. (9.7))
#
# $$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}$$
#
# where $c_{\text{donor}}$ and $c_{\text{cell}}$ are the costs of one donor and one
# cell.
#
# **What this cell does.** For a budget of 50,000 units, donor cost 1,000 and
# cell cost 2, $\sigma_b^2 = 0.2$, $\sigma_e^2 = 4$, computes the variance for
# every $m$ and marks $m^*$. **Output:** a figure.

# %%
budget, cd, cc, sb2, se2 = 50_000, 1000, 2, 0.2, 4
m = np.arange(1, 1001)
n_d = budget / (cd + m * cc)
var = sb2 / n_d + se2 / (n_d * m)
m_star = np.sqrt(se2 / sb2 * cd / cc)
fig, ax = plt.subplots()
ax.plot(m, var, color=COLORS["blue"], lw=2); ax.axvline(m_star, color=COLORS["red"], ls="--", label=f"m* = {m_star:.0f} cells per donor")
ax.set_xscale("log"); ax.set_xlabel("cells per donor m (budget fixed)"); ax.set_ylabel("variance of the estimate"); ax.legend()
ax.set_title(f"Fixed budget: the optimum is {m_star:.0f} cells x {budget / (cd + m_star * cc):.0f} donors")
show(fig, "donors_vs_cells")

# %% [markdown]
# **What you see.** A flat-bottomed curve: about 100 cells per donor is optimal
# here, and going to 1,000 cells per donor wastes most of the budget.
#
# ## 5. Depth versus replicates in RNA-seq
#
# (eqs. (9.8)-(9.9)):
#
# $$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right), \qquad n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}$$
#
# where $\lambda$ is the [log fold change](../../../glossary.md#fold-change-and-log-fold-change), $\mu$ the mean count (set by sequencing
# depth) and $\phi$ the [dispersion](../../../glossary.md#dispersion).
#
# **What this cell does.** Plots power against depth for several $n$
# (1.5-fold change, $\phi = 0.1$). **Output:** a figure.

# %%
mu = np.logspace(-0.5, 3, 200); lam = np.log(1.5)
fig, ax = plt.subplots()
for n, c in [(3, "red"), (5, "orange"), (10, "blue"), (20, "green")]:
    se = np.sqrt(2 / n * (1 / mu + 0.1))
    ax.plot(mu, st.norm.cdf(lam / se - 1.96), color=COLORS[c], lw=2, label=f"n = {n}")
ax.set_xscale("log"); ax.set_xlabel("mean count (depth)"); ax.set_ylabel("power"); ax.legend()
ax.set_title("Depth helps only until 1/mu is small next to phi")
show(fig, "depth_vs_replicates")

# %% [markdown]
# **What you see.** Each curve plateaus: beyond about 50 reads per gene, more
# depth buys nothing and only more replicates raise the ceiling.
#
# ## 6. Power by simulation
#
# (eq. (9.10)):
#
# $$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}$$
#
# where $B$ is the number of simulated datasets. This works for any design and
# analysis, including clustered ones where formulas fail.
#
# **What this cell does.** Simulates 4 vs 4 donors x 50 cells ($\rho = 0.2$,
# true shift 1 SD of donor means) analysed by [pseudobulk](../../../glossary.md#pseudobulk) [t-test](../../../glossary.md#t-test), for $B = 1000$.

# %%
def sim_power(n_donors, m, shift, rho=0.2, B=1000):
    hits = 0
    for _ in range(B):
        b = rng.normal(0, np.sqrt(rho), 2 * n_donors) + np.r_[np.zeros(n_donors), np.full(n_donors, shift)]
        cells = b[:, None] + rng.normal(0, np.sqrt(1 - rho), (2 * n_donors, m))
        mm = cells.mean(1); hits += st.ttest_ind(mm[:n_donors], mm[n_donors:]).pvalue < 0.05
    return hits / B
rows = [{"donors per group": n, "power (simulated)": sim_power(n, 50, 0.5)} for n in [3, 4, 6, 10]]
show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** With a shift of 0.5 (about 1 SD of donor means) you need
# about 10 donors per group for 80% power, however many cells.
#
# %% [markdown]
# **What this cell does.** Plots the simulated power against the number of
# donors per group (50 cells each). **Output:** a figure.

# %%
ptab = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(ptab["donors per group"], ptab["power (simulated)"], "o-", color=COLORS["blue"])
ax.axhline(0.8, ls="--", color="black", label="80% target"); ax.set_ylim(0, 1); ax.set_xlabel("donors per group"); ax.set_ylabel("power")
ax.legend(fontsize=8); ax.set_title("Power grows with donors, not cells")
show(fig, "sim_power")

# %% [markdown]
# **What you see.** Each point is 1,000 simulated experiments analysed exactly
# as planned (a t-test on donor means). Simulation handles designs that no
# formula covers.
#
# # Problems
#
# ## Problem 1: The 16/d^2 rule
#
# **Your task.** Use the rule to find $n$ per group for $d = 1$ and $d = 2$, then
# check the exact power at that $n$ with `power_exact` / `power.t.test`.
#
# **What you should see.** 16 and 4 per group, with exact power a little below
# 80% (the rule is slightly optimistic at small $n$).

# %%
with exercise():
    for d in [1.0, 2.0]:
        n = int(np.ceil(16 / d ** ___))
        print(f"d = {d}: n = {n} per group, exact power {power_exact(d, ___):.3f}")
## SOLUTION (uncomment to check)
# for d in [1.0, 2.0]:
#     n = int(np.ceil(16 / d ** 2))
#     print(f"d = {d}: n = {n} per group, exact power {power_exact(d, n):.3f}")

# %% [markdown]
# **Explanation.** The rule uses the [normal distribution](../../../glossary.md#normal-distribution); with few samples the
# t distribution's heavier tails cost a little power, so add one or two.
#
# ## Problem 2: Simulated power versus cells
#
# **Your task.** With 4 donors per group, compute simulated power for 10, 50 and
# 500 cells per donor.
#
# **What you should see.** Power barely changes with cells: the donor variance
# dominates.

# %%
with exercise():
    show_table(pd.DataFrame({"cells per donor": [10, 50, 500],
                             "power": [sim_power(4, m, 0.5, B=500) for m in [10, 50, ___]]}))
## SOLUTION (uncomment to check)
# show_table(pd.DataFrame({"cells per donor": [10, 50, 500],
#                          "power": [sim_power(4, m, 0.5, B=500) for m in [10, 50, 500]]}))

# %% [markdown]
# **Explanation.** As eq. (1.5) predicts, more cells shrink only the within-donor
# term.
#
# ## What to take away
#
# 1. $n \approx 16/d^2$ per group for 80% power; small studies see only huge effects.
# 2. Observed power restates the p-value.
# 3. Pairing divides the needed $n$ by $1/(1-r)$; clustering multiplies it by
#    the [design effect](../../../glossary.md#design-effect).
# 4. Optimise cells per donor with eq. (9.7); depth plateaus, replicates do not.
# 5. Simulate power for anything non-standard.
#
# **Next:** [Module 10](10_correlation_and_dependence.ipynb).
