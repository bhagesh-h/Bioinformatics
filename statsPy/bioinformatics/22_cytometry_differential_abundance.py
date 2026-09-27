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
# # Applied 22: Flow and mass cytometry: differential abundance and state
#
# **Curriculum link:** `stats.md` -> Topic 22, equations (22.1)-(22.4)
# ([Topic 22](../../../stats.md#topic-22-flow-mass-and-imaging-cytometry))
# **Core modules used:** 01 (units), 02 (arcsinh), 13 (offsets), 18 (clustering), 19 (batch), 33 (moderation)
#
# **Next:** [Applied 23 Methylation](23_methylation_epigenomics.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | Bodenmiller et al. 2012, the `diffcyt` BCR-XL CyTOF data: 8 donors, reference vs stimulated |
# | **Design** | Paired; samples acquired on two days |
# | **Unit of inference** | the **sample/donor** (8), not the event (tens of thousands) |
# | **Here** | Simulated events: 5 cell populations, 5 lineage markers, 2 signalling ("state") markers |
#
# **The two questions.** Does stimulation change how *many* cells of each
# population there are (differential abundance, DA), and does it change marker
# levels *within* a population (differential state, DS)?
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the arcsinh transformation, eq. (2.5) | `np.arcsinh` |
# | [clustering](../../../glossary.md#clustering) on lineage markers | `sklearn.cluster.KMeans` |
# | event level to sample level, eq. (22.1) | counts and medians by group |
# | DA with a total-events [offset](../../../glossary.md#offset), eq. (22.2) | quasi-Poisson [GLM](../../../glossary.md#generalised-linear-model) |
# | DS on per-sample medians with moderation, eq. (22.3), (20.6) | paired differences |
# | rare populations, eq. (22.4); acquisition day as a [batch effect](../../../glossary.md#batch-effect) | adding a [covariate](../../../glossary.md#covariate) |
#
# **Where this fits.** Cytometry shares the structure of Applied 21 (many
# cells, few donors) with continuous marker intensities instead of counts, and
# adds the [compositional](../../../glossary.md#compositional-data) view of abundance that Applied 26 develops.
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
from sklearn.cluster import KMeans

OUT = setup("22_cytometry_differential_abundance")
rng = np.random.default_rng(22)

# %% [markdown]
# ## 1. Simulating a paired CyTOF experiment
#
# **What this cell does.** Creates 16 samples (8 donors x reference/stimulated)
# of about 3,000 events each. Each event belongs to one of 5 populations
# defined by 5 lineage markers; 2 state markers (pS6, pERK) are measured too.
# Stimulation raises the B cell share 1.6-fold and pS6 in B cells by 1 unit
# (on the arcsinh scale). Samples were acquired on two days, and day 2 reads
# 0.5 units higher on pERK in every population. Raw intensities are
# $5\sinh(z)$ plus instrument noise, so they span decades and can be negative.
# **Output:** a table of events per sample.

# %%
pops = ["CD4 T", "CD8 T", "B", "NK", "Mono"]; lineage = ["CD3", "CD4", "CD8", "CD19", "CD14"]; state = ["pS6", "pERK"]
centre = np.array([[4, 4, .5, .5, .5], [4, .5, 4, .5, .5], [.5, .5, .5, 4, .5], [.5, .5, 2, .5, .5], [.5, 2, .5, .5, 4]])
nd = 8; s_donor = np.repeat(np.arange(nd), 2); s_cond = np.tile([0, 1], nd)
s_day = np.where(s_donor < 6, s_cond, 1 - s_cond)            # most stimulated samples on day 2 (day = 1)
prop0 = np.array([0.3, 0.2, 0.15, 0.1, 0.25]); dprop = np.exp(rng.normal(0, 0.2, (nd, 5)))
dstate = rng.normal(0, 0.2, (nd, 5, 2))
ev_sample, ev_pop, raw = [], [], []
for i in range(16):
    p_ = prop0 * dprop[s_donor[i]] * np.where((np.arange(5) == 2) & (s_cond[i] == 1), 1.6, 1.0); p_ /= p_.sum()
    n_ev = rng.poisson(3000); pop = rng.choice(5, n_ev, p=p_)
    z_lin = centre[pop] + rng.normal(0, 0.5, (n_ev, 5))
    z_st = 1.5 + dstate[s_donor[i], pop] + rng.normal(0, 0.6, (n_ev, 2))
    z_st[:, 0] += 1.0 * ((pop == 2) & (s_cond[i] == 1))    # pS6 up in stimulated B cells
    z_st[:, 1] += 0.5 * s_day[i]                             # acquisition-day shift on pERK
    z = np.column_stack([z_lin, z_st])
    raw.append(5 * np.sinh(z) + rng.normal(0, 2, z.shape)); ev_sample.append(np.full(n_ev, i)); ev_pop.append(pop)
raw, ev_sample, ev_pop = np.vstack(raw), np.concatenate(ev_sample), np.concatenate(ev_pop)
show_table(pd.DataFrame({"donor": s_donor + 1, "stimulated": s_cond, "day": s_day + 1,
                         "events": np.bincount(ev_sample)}).T)

# %% [markdown]
# **What you see.** 16 samples of about 3,000 events: nearly 50,000 events but
# only 8 donors. Note how day and stimulation overlap: that will matter in
# section 7.
#
# %% [markdown]
# **What this cell does.** Draws the true population make-up of every sample
# as stacked bars (the simulation's labels, before any clustering).
# **Output:** a figure.

# %%
comp = np.array([np.bincount(ev_pop[ev_sample == i], minlength=5) for i in range(16)], float)
comp /= comp.sum(1, keepdims=True)
fig, ax = plt.subplots(figsize=(8, 3.4)); bottom = np.zeros(16)
for c_, col in zip(range(5), ["blue", "purple", "green", "orange", "red"]):
    ax.bar(range(16), comp[:, c_], bottom=bottom, color=COLORS[col], label=pops[c_]); bottom += comp[:, c_]
ax.set_xticks(range(16), [f"D{d + 1}{'S' if c else 'R'}" for d, c in zip(s_donor, s_cond)], fontsize=7)
ax.set_ylabel("share of events"); ax.legend(fontsize=7, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 1.0))
show(fig, "true_composition")

# %% [markdown]
# **What you see.** The green B cell band is thicker in every stimulated
# sample (S) than in its donor's reference sample (R): the abundance change
# the DA analysis of section 5 should find.
#
# ## 2. The arcsinh transformation
#
# Intensities span several decades and can be negative after compensation or
# background subtraction, so logs fail. The arcsinh transform (eq. (2.5)),
# $\operatorname{arcsinh}(x/c)$ with cofactor $c = 5$ for CyTOF ($\approx 150$
# for flow), is linear near 0 and logarithmic for large $x$.
#
# **What this cell does.** Plots CD19 on the raw and transformed scales.
# **Output:** a two-panel figure.

# %%
Z = np.arcsinh(raw / 5)                                        # (2.5), cofactor 5
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.4))
ax1.hist(raw[:, 3], bins=100, color=COLORS["grey"]); ax1.set_xlabel("raw CD19 intensity"); ax1.set_ylabel("events")
ax1.set_title("Raw: everything squashed near 0")
ax2.hist(Z[:, 3], bins=100, color=COLORS["blue"]); ax2.set_xlabel("arcsinh(CD19 / 5)"); ax2.set_title("Transformed: negative and positive populations separate")
show(fig, "arcsinh")

# %% [markdown]
# **What you see.** On the raw scale the B cells' high CD19 forms a long tail
# and everything else is a spike at 0. After arcsinh there are two clear
# peaks: CD19-negative and CD19-positive events.
#
# ## 3. Clustering on lineage markers only
#
# Clusters should be defined by **type** (lineage) markers. If the state
# markers being tested were used for clustering, the test would be circular
# (Module 18).
#
# **What this cell does.** Runs [k-means](../../../glossary.md#k-means-and-silhouette) with $k = 5$ on the 5 transformed
# lineage markers of all events, names each cluster after the nearest known
# population centre, and plots CD4 against CD8 coloured by cluster.
# **Output:** a figure and the agreement with the true populations.

# %%
km = KMeans(n_clusters=5, n_init=5, random_state=0).fit(Z[:, :5])
name_of = [int(np.argmin(((centre - c) ** 2).sum(1))) for c in km.cluster_centers_]   # cluster -> population
cl = np.array(name_of)[km.labels_]
print(f"events assigned to their true population: {np.mean(cl == ev_pop):.1%}")
sub = rng.choice(len(cl), 4000, replace=False)
fig, ax = plt.subplots(figsize=(5.5, 4.4))
for c_, col in zip(range(5), ["blue", "purple", "green", "orange", "red"]):
    m_ = sub[cl[sub] == c_]; ax.scatter(Z[m_, 1], Z[m_, 2], s=3, color=COLORS[col], label=pops[c_])
ax.set_xlabel("arcsinh CD4"); ax.set_ylabel("arcsinh CD8"); ax.legend(fontsize=8, markerscale=3); ax.set_title("k-means clusters (4,000 events shown)")
show(fig, "clusters")

# %% [markdown]
# **What you see.** CD4 T, CD8 T and the double-negative populations
# separate; nearly every event lands in its true population.
#
# ## 4. From events to sample-level tables
#
# Eq. (22.1) reduces the events to two tables: counts $Y_{ci}$ (events of
# cluster $c$ in sample $i$) and state medians
# $\bar m_{cji} = \operatorname{median}_{k\in(c,i)} m_{jk}$ (median of marker
# $j$ over those events). All inference uses these; $n$ is the number of
# samples.
#
# **What this cell does.** Builds both tables and shows the pS6 medians as a
# heatmap (cluster x sample). **Output:** a figure.

# %%
Y = np.array([[np.sum((cl == c_) & (ev_sample == i)) for i in range(16)] for c_ in range(5)])     # 5 x 16
M = np.array([[[np.median(Z[(cl == c_) & (ev_sample == i), 5 + j]) for i in range(16)] for j in range(2)] for c_ in range(5)])  # 5 x 2 x 16
fig, ax = plt.subplots(figsize=(8, 3.2))
im = ax.imshow(M[:, 0, :], aspect="auto", cmap="viridis")
ax.set_yticks(range(5), pops); ax.set_xticks(range(16), [f"D{d + 1}{'S' if c else 'R'}" for d, c in zip(s_donor, s_cond)], fontsize=7)
fig.colorbar(im, ax=ax, label="median arcsinh pS6"); ax.set_title("pS6 per cluster and sample (R reference, S stimulated)")
show(fig, "ps6_heatmap")

# %% [markdown]
# **What you see.** The B cell row is brighter in every stimulated (S)
# sample than in its paired reference (R): a DS signal visible by eye.
#
# ## 5. Differential abundance
#
# Eq. (22.2) models the counts with the total as an offset:
# $Y_{ci} \sim \mathrm{NB}(\mu_{ci},\phi_c)$,
# $\log\mu_{ci} = \log(\text{total}_i) + \mathbf x_i^\top\boldsymbol\beta_c$,
# where $\text{total}_i$ is the number of events in sample $i$ and
# $\boldsymbol\beta_c$ the [log fold changes](../../../glossary.md#fold-change-and-log-fold-change) in proportion. We fit a
# quasi-Poisson GLM with condition and donor (pairing).
#
# **What this cell does.** Fits the model per cluster and plots the log2
# fold changes with 95% CIs. **Output:** a figure.

# %%
tot = Y.sum(0)
Xd = np.column_stack([np.ones(16), s_cond] + [(s_donor == d).astype(float) for d in range(1, nd)])
da = []
for c_ in range(5):
    f = sm.GLM(Y[c_], Xd, family=sm.families.Poisson(), offset=np.log(tot)).fit(scale="X2")   # (22.2), quasi-Poisson
    da.append([f.params[1] / np.log(2), 1.96 * f.bse[1] / np.log(2), f.pvalues[1]])
da = pd.DataFrame(da, columns=["log2FC", "CI half-width", "p"], index=pops)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.errorbar(range(5), da.log2FC, yerr=da["CI half-width"], fmt="o", color=COLORS["purple"], capsize=4)
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(range(5), pops); ax.set_ylabel("log2 fold change in proportion")
ax.set_title("DA: B cells expand; others shrink slightly as proportions")
show(fig, "abundance")
show_table(da)

# %% [markdown]
# **What you see.** B cells rise by about $\log_2 1.6 \approx 0.68$ minus the
# dilution of the total; the other populations dip a little as proportions,
# the compositional effect of Applied 21.
#
# ## 6. Differential state
#
# Eq. (22.3) fits a [linear model](../../../glossary.md#linear-regression) to the medians,
# $\bar m_{cji} = \mathbf x_i^\top\boldsymbol\beta_{cj} + \varepsilon$, for each
# cluster $c$ and marker $j$. With the paired design this is a test on the 8
# within-donor differences. We moderate the [variances](../../../glossary.md#variance) across the 10
# cluster x marker tests (eq. (20.6), $d_0 = 4$, $s_0^2$ = median variance).
#
# **What this cell does.** Computes the mean paired difference, moderated $t$
# and BH-adjusted [p-values](../../../glossary.md#p-value) for all 10 tests. **Output:** a figure.

# %%
D = M[:, :, s_cond == 1] - M[:, :, s_cond == 0]                  # 5 x 2 x 8 paired differences
est, s2 = D.mean(2), D.var(2, ddof=1); d0, dg = 4, 7
s2_mod = (d0 * np.median(s2) + dg * s2) / (d0 + dg)              # (20.6)
t_mod = est / np.sqrt(s2_mod / 8); p_ds = 2 * st.t.sf(np.abs(t_mod), dg + d0)
flat = p_ds.ravel(); o = np.argsort(flat); r_ = flat[o] * 10 / np.arange(1, 11)   # BH over the 10 tests
adj = np.empty(10); adj[o] = np.minimum(1, np.minimum.accumulate(r_[::-1])[::-1]); padj = adj.reshape(5, 2)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
for j, (mk, col) in enumerate(zip(state, ["blue", "orange"])):
    xs = np.arange(5) + (j - 0.5) * 0.25
    ax.scatter(xs, est[:, j], s=[120 if q < 0.05 else 30 for q in padj[:, j]], color=COLORS[col], label=mk)
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(range(5), pops); ax.set_ylabel("mean change in median (arcsinh)")
ax.legend(fontsize=8); ax.set_title("DS (large dots: BH-adjusted p < 0.05)")
show(fig, "state")
show_table(pd.DataFrame({"pS6 change": est[:, 0], "pS6 padj": padj[:, 0], "pERK change": est[:, 1], "pERK padj": padj[:, 1]}, index=pops))

# %% [markdown]
# **What you see.** pS6 rises in B cells, as simulated. But pERK appears to
# rise in **every** population, which no biology in this simulation did.
# Something shared by all populations differs between the paired samples...
#
# ## 7. Acquisition day is a batch effect
#
# Six of the eight stimulated samples were run on day 2, and day 2 reads
# higher on pERK. Within most donors, "stimulated" and "day 2" are the same
# [contrast](../../../glossary.md#contrast). Put day in the design (eq. (19.4)); donors 7 and 8, run the other
# way round, make the two separable.
#
# **What this cell does.** Refits the pERK medians per cluster with a linear
# model: condition + donor, and condition + day + donor. **Output:** a figure.

# %%
def cond_effect(y, with_day):
    Xm = np.column_stack([Xd] + ([s_day] if with_day else []))
    f = sm.OLS(y, Xm).fit(); return f.params[1], 1.96 * f.bse[1]
rows = np.array([[*cond_effect(M[c_, 1], False), *cond_effect(M[c_, 1], True)] for c_ in range(5)])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.errorbar(np.arange(5) - 0.12, rows[:, 0], yerr=rows[:, 1], fmt="o", color=COLORS["red"], capsize=3, label="condition + donor")
ax.errorbar(np.arange(5) + 0.12, rows[:, 2], yerr=rows[:, 3], fmt="s", color=COLORS["blue"], capsize=3, label="condition + day + donor")
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(range(5), pops); ax.set_ylabel("pERK stimulation effect (95% CI)")
ax.legend(fontsize=8); ax.set_title("Adjusting for day removes the false pERK signal")
show(fig, "acquisition_day")

# %% [markdown]
# **What you see.** Without day the pERK "effect" is about 0.25 everywhere
# (half the day shift, because 6 of 8 pairs are confounded and 2 are reversed);
# with day in the model the intervals sit on 0. The intervals are wide because
# only 2 donors separate day from condition: balance acquisition days across
# conditions at the design stage, and run a bridging reference sample every day.
#
# # Problems
#
# ## Problem 1: How many events does a rare population need?
#
# **Your task.** Using eq. (22.4), $\mathrm{RSE} \approx 1/\sqrt{Y}$, compute
# the relative SE for 25 and 100 events, and the events needed for 5%.
#
# **What you should see.** 20%, 10%, and 400 events.

# %%
with exercise():
    for y_ in (25, 100):
        print(f"{y_} events: RSE {1 / np.sqrt(y_):.0%}")
    print(f"events for 5% RSE: {1 / ___ ** 2:.0f}")
## SOLUTION (uncomment to check)
# for y_ in (25, 100):
#     print(f"{y_} events: RSE {1 / np.sqrt(y_):.0%}")
# print(f"events for 5% RSE: {1 / 0.05 ** 2:.0f}")

# %% [markdown]
# **Explanation.** Halving the RSE needs four times the events; fix the
# minimum-event threshold before looking at results.
#
# ## Problem 2: The arcsinh transform
#
# **Your task.** Transform raw intensities $-10, 0, 5, 50, 500$ with cofactor 5.
#
# **What you should see.** $-1.444, 0, 0.881, 2.998, 5.298$: linear near 0,
# logarithmic for large values.

# %%
with exercise():
    x2 = np.array([-10, 0, 5, 50, 500])
    print(np.round(np.arcsinh(x2 / ___), 3))
## SOLUTION (uncomment to check)
# x2 = np.array([-10, 0, 5, 50, 500])
# print(np.round(np.arcsinh(x2 / 5), 3))

# %% [markdown]
# **Explanation.** From 50 to 500 (10-fold) adds $\ln 10 \approx 2.3$, as a log
# would; negative values stay defined.
#
# ## Problem 3: The size of the multiplicity family
#
# **Your task.** A panel with 20 clusters, 15 state markers and 3 contrasts:
# how many DS hypotheses, and what is the [Bonferroni](../../../glossary.md#bonferroni-correction) threshold at 0.05?
#
# **What you should see.** 900 hypotheses; threshold $5.6\times10^{-5}$.

# %%
with exercise():
    m3 = 20 * 15 * ___
    print(f"{m3} hypotheses;  Bonferroni threshold {0.05 / m3:.1e}")
## SOLUTION (uncomment to check)
# m3 = 20 * 15 * 3
# print(f"{m3} hypotheses;  Bonferroni threshold {0.05 / m3:.1e}")

# %% [markdown]
# **Explanation.** State the family you adjusted over (clusters x markers x
# contrasts); [FDR](../../../glossary.md#false-discovery-rate) control over the whole grid is the usual choice.
#
# ## What to take away
#
# 1. The specimen is $n$; events are measurements.
# 2. Transform with arcsinh; cluster on lineage markers only.
# 3. Reduce to sample-level counts and medians (22.1).
# 4. DA: counts with a total offset; DS: moderated models on medians.
# 5. Acquisition day is a batch effect: balance it and model it.
#
# **Next:** [Applied 23](23_methylation_epigenomics.ipynb).
