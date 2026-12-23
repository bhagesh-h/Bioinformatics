#!/usr/bin/env python3
"""Draw every figure used by the documentation (docs/topics and docs/terms).

Each figure is one small function below, registered with @figure("group",
"name"). Running this tool redraws them all into

    docs/figures/<group>/<name>.png

so the Markdown can show them. The figures are annotated on the picture itself
(arrows, shaded regions, labels), because a figure that needs a paragraph to
explain it has not done its job.

Run inside the Python container, as your own user:

    docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
        -v "$PWD":/work -w /work learn-stats-py:1.0 python tools/build_figures.py

    python tools/build_figures.py glossary      # one group
    python tools/build_figures.py stats sd_vs_se    # one figure

Every simulation uses a fixed seed, so the figures are identical on every run.
"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import scipy.stats as st

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(ROOT, "docs", "figures")

BLUE, RED, ORANGE, GREEN, PURPLE, GREY = ("#2166ac", "#b2182b", "#e08214",
                                          "#1b7837", "#762a83", "#636363")
plt.rcParams.update({
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "legend.frameon": False,
    "figure.dpi": 110, "savefig.dpi": 110,
})

REGISTRY = {}


def figure(group, name):
    def wrap(fn):
        REGISTRY[(group, name)] = fn
        return fn
    return wrap


def text_boxes(fig):
    """(label, bbox) for every visible piece of text and every legend."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    out = []
    for t in fig.texts:
        if t.get_visible() and t.get_text().strip():
            out.append((t.get_text(), t.get_window_extent(r)))
    for ax in fig.axes:
        texts = [ax.title, ax._left_title, ax._right_title] + list(ax.texts)
        if ax.axison:
            texts += [ax.xaxis.label, ax.yaxis.label]
            for axis in (ax.xaxis, ax.yaxis):
                for tick in axis._update_ticks():      # only ticks actually drawn
                    texts += [lab for lab, on in ((tick.label1, tick.label1.get_visible()),
                                                  (tick.label2, tick.label2.get_visible())) if on]
        for t in texts:
            if t.get_visible() and t.get_text().strip():
                out.append((t.get_text(), t.get_window_extent(r)))
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            out.append(("<legend>", leg.get_window_extent(r)))
    return out


def overlaps(fig, min_px=1):
    """Pairs of text items whose boxes overlap by more than min_px in both
    directions. A figure with any is not saved as finished (see main)."""
    boxes = text_boxes(fig)
    found = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            dx = min(a.x1, b.x1) - max(a.x0, b.x0)
            dy = min(a.y1, b.y1) - max(a.y0, b.y0)
            if dx > min_px and dy > min_px:
                found.append((boxes[i][0][:30], boxes[j][0][:30]))
    return found


def save(fig, group, name):
    os.makedirs(os.path.join(FIG_DIR, group), exist_ok=True)
    if fig.get_layout_engine() is None:                 # constrained figures lay out themselves
        fig.tight_layout()
    clash = overlaps(fig)
    fig.savefig(os.path.join(FIG_DIR, group, name + ".png"), bbox_inches="tight")
    plt.close(fig)
    return clash


def note(ax, text, xy, xytext, color=GREY):
    ax.annotate(text, xy=xy, xytext=xytext, fontsize=8.5, color=color,
                arrowprops=dict(arrowstyle="->", color=color, lw=1))


# ============================================================================
# 1. Data: what you measure, and on whom
# ============================================================================

@figure("glossary", "unit_of_replication")
def fig_unit_of_replication():
    rng = np.random.default_rng(1)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    means = [21.5, 24.5, 23.0]
    for i, (m, c) in enumerate(zip(means, (BLUE, ORANGE, GREEN))):
        y = rng.normal(m, 1.2, 40)
        ax[0].scatter(np.full(40, i) + rng.uniform(-0.18, 0.18, 40), y, s=10,
                      color=c, alpha=0.6)
        ax[0].hlines(m, i - 0.3, i + 0.3, color="black", lw=2)
    ax[0].set_xticks([0, 1, 2], ["mouse 1", "mouse 2", "mouse 3"])
    ax[0].set_ylabel("cell measurement")
    ax[0].set_title("120 cells, but only 3 units")
    ax[0].text(1, 18.2, "cells from one mouse resemble each other:\n"
               "they are sub-samples, not replicates", ha="center", fontsize=8.5)

    sb2, se2 = 4.0, 9.0
    m = np.arange(1, 201)
    for n, c in ((3, BLUE), (6, ORANGE), (12, GREEN)):
        ax[1].plot(m, sb2 / n + se2 / (n * m), color=c, lw=2, label=f"n = {n} units")
        ax[1].axhline(sb2 / n, color=c, ls=":", lw=1)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("m = measurements per unit (log scale)")
    ax[1].set_ylabel(r"Var(mean) = $\sigma_b^2/n + \sigma_e^2/(nm)$")
    ax[1].set_title("More cells hit a floor; more units lower it")
    note(ax[1], r"floor $\sigma_b^2/n$", (150, sb2 / 3), (12, 2.0), BLUE)
    ax[1].legend(fontsize=8)
    return fig


@figure("glossary", "compositional")
def fig_compositional():
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4))
    labels = ["before", "after"]
    a1, a2 = [100, 200], [100, 100]
    ax[0].bar(labels, a1, color=BLUE, label="cell type 1")
    ax[0].bar(labels, a2, bottom=a1, color=ORANGE, label="cell type 2")
    ax[0].set_ylabel("absolute number of cells")
    ax[0].set_title("What happened: type 1 doubled")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[0].text(1, 250, "type 2 unchanged\n(100 cells)", ha="center", fontsize=8.5)
    p1 = [a / (a + b) for a, b in zip(a1, a2)]
    p2 = [b / (a + b) for a, b in zip(a1, a2)]
    ax[1].bar(labels, p1, color=BLUE)
    ax[1].bar(labels, p2, bottom=p1, color=ORANGE)
    ax[1].set_ylabel("proportion of cells")
    ax[1].set_title("What you see: type 2 'fell' by a third")
    for i, (u, v) in enumerate(zip(p1, p2)):
        ax[1].text(i, u + v / 2, f"{v:.2f}", ha="center", color="white", fontweight="bold")
        ax[1].text(i, u / 2, f"{u:.2f}", ha="center", color="white", fontweight="bold")
    return fig


@figure("glossary", "causal_roles")
def fig_causal_roles():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.1))
    specs = [
        ("Confounder: adjust for it", {"C": (0.5, 0.85), "X": (0.1, 0.2), "Y": (0.9, 0.2)},
         [("C", "X"), ("C", "Y"), ("X", "Y")], "C causes both X and Y"),
        ("Mediator: do not adjust (for the total effect)",
         {"X": (0.1, 0.5), "M": (0.5, 0.85), "Y": (0.9, 0.5)},
         [("X", "M"), ("M", "Y"), ("X", "Y")], "X acts on Y partly through M"),
        ("Collider: never adjust or select on it",
         {"X": (0.1, 0.85), "Y": (0.9, 0.85), "S": (0.5, 0.2)},
         [("X", "S"), ("Y", "S")], "X and Y both cause S"),
    ]
    for ax, (title, pos, edges, cap) in zip(axes, specs):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.05); ax.axis("off")
        ax.set_title(title, fontsize=9.5)
        for k, (x, y) in pos.items():
            col = {"X": BLUE, "Y": RED}.get(k, PURPLE)
            ax.add_patch(plt.Circle((x, y), 0.09, color=col, alpha=0.9))
            ax.text(x, y, k, ha="center", va="center", color="white",
                    fontweight="bold", fontsize=12)
        for a, b in edges:
            (x0, y0), (x1, y1) = pos[a], pos[b]
            d = np.hypot(x1 - x0, y1 - y0)
            ux, uy = (x1 - x0) / d, (y1 - y0) / d
            ax.add_patch(FancyArrowPatch((x0 + ux * 0.1, y0 + uy * 0.1),
                                         (x1 - ux * 0.1, y1 - uy * 0.1),
                                         arrowstyle="-|>", mutation_scale=14,
                                         color=GREY, lw=1.5))
        ax.text(0.5, -0.02, cap, ha="center", fontsize=8.5, color=GREY)
    return fig


@figure("glossary", "pseudoreplication")
def fig_pseudoreplication():
    fig, ax = plt.subplots(figsize=(6.4, 3.5))
    n, m = 4, np.arange(1, 401)
    for rho, c in ((0.0, GREY), (0.05, BLUE), (0.2, ORANGE), (0.5, RED)):
        ax.plot(m, n * m / (1 + (m - 1) * rho), color=c, lw=2, label=f"ICC = {rho}")
    ax.set_xlabel("cells per mouse (m), with n = 4 mice")
    ax.set_ylabel("effective sample size")
    ax.set_title(r"$n_{eff} = nm\,/\,(1 + (m-1)\rho)$")
    ax.set_yscale("log")
    note(ax, "800 rows, but only ~20\neffective at ICC = 0.2", (200, 800 / 40.8), (230, 150), ORANGE)
    ax.legend(fontsize=8)
    return fig


# ============================================================================
# 2. Describing data
# ============================================================================

@figure("glossary", "mean_median")
def fig_mean_median():
    rng = np.random.default_rng(4)
    y = rng.lognormal(2.5, 0.7, 400)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    ax[0].hist(y, bins=45, color=BLUE, alpha=0.7)
    ax[0].axvline(np.mean(y), color=RED, lw=2, label=f"mean {np.mean(y):.1f}")
    ax[0].axvline(np.median(y), color=ORANGE, lw=2, label=f"median {np.median(y):.1f}")
    ax[0].set_title("Skewed data: the long tail pulls the mean")
    ax[0].set_xlabel("expression"); ax[0].legend(fontsize=8)
    w = np.array([21.9, 22.1, 23.0, 24.8, 25.5])
    w2 = w.copy(); w2[-1] = 255
    for row, (vals, lab) in enumerate(((w, "as measured"), (w2, "one typo: 25.5 -> 255"))):
        ax[1].scatter(vals, np.full(5, row), color=BLUE, zorder=3)
        ax[1].scatter([vals.mean()], [row + 0.18], marker="v", color=RED, s=60, zorder=3)
        ax[1].scatter([np.median(vals)], [row - 0.18], marker="^", color=ORANGE, s=60, zorder=3)
        ax[1].text(vals.mean(), row + 0.32, f"mean {vals.mean():.1f}", color=RED,
                   ha="center", fontsize=8)
        ax[1].text(np.median(vals), row - 0.42, f"median {np.median(vals):.1f}",
                   color=ORANGE, ha="center", fontsize=8)
    ax[1].set_yticks([0, 1], ["as measured", "one typo"])
    ax[1].set_xscale("log"); ax[1].set_ylim(-0.7, 1.7)
    ax[1].set_xticks([20, 30, 50, 100, 200], ["20", "30", "50", "100", "200"])
    ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[1].set_xlabel("weight (g, log scale)")
    ax[1].set_title("The median ignores the extreme value")
    return fig


@figure("glossary", "variance")
def fig_variance():
    y = np.array([20.0, 22.0, 24.0, 23.0, 21.0])
    m = y.mean()
    fig, ax = plt.subplots(figsize=(9.5, 4.2))
    x = 3.0 * np.arange(len(y))          # 3 g apart: room for a 2 x 2 square
    ax.axhline(m, color=RED, lw=2)
    ax.text(x[-1] + 1.3, m + 0.12, f"mean = {m:.0f}", color=RED)
    for xi, yi in zip(x, y):
        d = yi - m
        ax.add_patch(plt.Rectangle((xi, min(yi, m)), abs(d), abs(d), color=ORANGE, alpha=0.3))
        ax.vlines(xi, m, yi, color=BLUE, lw=2)
        ax.scatter(xi, yi, color=BLUE, s=50, zorder=3)
        ax.text(xi - 0.15, yi + (0.25 if d >= 0 else -0.45),
                f"d = {d:+.0f}, d² = {d * d:.0f}", fontsize=8, ha="right" if d < 0 else "left")
    ss = ((y - m) ** 2).sum()
    ax.set_title(f"Variance = sum of the orange squares / (n - 1) = {ss:.0f} / {len(y) - 1} "
                 f"= {ss / (len(y) - 1):.1f} g²")
    ax.set_xticks(x, [f"mouse {i + 1}" for i in range(len(y))])
    ax.set_xlim(-2.5, x[-1] + 3.5)
    ax.set_ylabel("weight (g)"); ax.set_aspect("equal"); ax.set_ylim(19, 25)
    ax.grid(False)
    return fig


@figure("glossary", "standard_deviation")
def fig_standard_deviation():
    rng = np.random.default_rng(7)
    mu, sd = 24, 2
    y = rng.normal(mu, sd, 300)
    g = np.linspace(16, 32, 300)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].hist(y, bins=30, color=GREY, alpha=0.6)
    ax[0].axvline(y.mean(), color=RED, lw=2)
    ax[0].annotate("", xy=(y.mean() + y.std(ddof=1), 36), xytext=(y.mean(), 36),
                   arrowprops=dict(arrowstyle="<->", color=RED, lw=1.5))
    ax[0].text(y.mean() + 1, 38, f"SD = {y.std(ddof=1):.1f} g", color=RED, ha="center")
    ax[0].set_ylim(0, 44)
    ax[0].set_title("300 mice: the SD is a typical distance from the mean")
    ax[0].set_xlabel("weight (g)"); ax[0].set_ylabel("mice")
    pdf = st.norm.pdf(g, mu, sd)
    ax[1].plot(g, pdf, color=BLUE, lw=2)
    for k, c, a in ((2, ORANGE, 0.25), (1, RED, 0.35)):
        m_ = (g >= mu - k * sd) & (g <= mu + k * sd)
        ax[1].fill_between(g[m_], pdf[m_], color=c, alpha=a, lw=0)
    ax[1].text(mu, 0.07, "68%", ha="center", color="black", fontweight="bold")
    ax[1].text(mu - 1.5 * sd, 0.012, "13.5%", ha="center", fontsize=8)
    ax[1].text(mu + 1.5 * sd, 0.012, "13.5%", ha="center", fontsize=8)
    for k, yy in ((1, 0.235), (2, 0.262)):
        ax[1].annotate("", xy=(mu - k * sd, yy), xytext=(mu + k * sd, yy),
                       arrowprops=dict(arrowstyle="<->", color=RED if k == 1 else ORANGE))
        ax[1].text(mu, yy + 0.006, f"mean ± {k} SD holds {'68' if k == 1 else '95'}%",
                   ha="center", fontsize=8.5, color=RED if k == 1 else ORANGE)
    ax[1].set_ylim(0, 0.3); ax[1].set_yticks([])
    ax[1].set_title("For a normal curve: 68% within 1 SD, 95% within 2")
    ax[1].set_xlabel("weight (g)")
    ax = ax[1]
    return fig


@figure("glossary", "skewness")
def fig_skewness():
    rng = np.random.default_rng(8)
    data = [(-rng.gamma(2, 1, 3000), "left-skewed (negative)"),
            (rng.normal(0, 1, 3000), "symmetric (zero)"),
            (rng.gamma(2, 1, 3000), "right-skewed (positive)")]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.0))
    for a, (y, t) in zip(ax, data):
        a.hist(y, bins=45, color=BLUE, alpha=0.7)
        a.axvline(np.mean(y), color=RED, lw=2, label="mean")
        a.axvline(np.median(y), color=ORANGE, lw=2, ls="--", label="median")
        a.set_title(f"{t}\nskew = {st.skew(y):.2f}")
        a.set_yticks([])
    ax[0].legend(fontsize=8)
    return fig


@figure("glossary", "log_transform")
def fig_log_transform():
    rng = np.random.default_rng(9)
    y = rng.lognormal(4, 1.1, 2000)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.3))
    ax[0].hist(y, bins=60, color=BLUE, alpha=0.7)
    ax[0].set_title("Raw counts: a few huge values dominate")
    ax[0].set_xlabel("count")
    ax[1].hist(np.log2(y + 1), bins=60, color=GREEN, alpha=0.7)
    ax[1].set_title("log2(count + 1): symmetric, doublings are equal steps")
    ax[1].set_xlabel("log2(count + 1)")
    top = ax[1].get_ylim()[1]
    ax[1].set_ylim(0, top * 1.35)
    for v, lab in ((4, "15"), (6, "63"), (8, "255")):
        ax[1].axvline(v, color=GREY, ls=":", lw=1)
        ax[1].text(v, top * 1.03, f"count {lab}", ha="center", fontsize=7.5, color=GREY)
    ax[1].text(2.6, top * 1.15, "each step of 1\n= one doubling", ha="center", fontsize=8.5)
    ax[0].set_ylabel("genes")
    return fig


@figure("glossary", "histogram")
def fig_histogram():
    rng = np.random.default_rng(10)
    y = np.concatenate([rng.normal(20, 2, 300), rng.normal(27, 1.5, 150)])
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.0))
    for a, b in zip(ax, (5, 25, 120)):
        a.hist(y, bins=b, density=True, color=BLUE, alpha=0.6)
        g = np.linspace(12, 32, 300)
        a.plot(g, (300 * st.norm.pdf(g, 20, 2) + 150 * st.norm.pdf(g, 27, 1.5)) / 450,
               color=RED, lw=1.5)
        a.set_title({5: "5 bins: second hump hidden",
                     25: "25 bins: two groups visible",
                     120: "120 bins: noise dominates"}[b])
        a.set_yticks([])
    return fig


@figure("glossary", "box_plot")
def fig_box_plot():
    rng = np.random.default_rng(11)
    y = np.append(rng.normal(23, 1.6, 40), [30.5])
    fig, ax = plt.subplots(figsize=(8.5, 4.0))
    ax.boxplot(y, orientation="horizontal", widths=0.5, positions=[1],
               boxprops=dict(color=BLUE, lw=1.5), medianprops=dict(color=RED, lw=2),
               flierprops=dict(marker="o", markerfacecolor=RED))
    ax.scatter(y, np.full(len(y), 0.45) + rng.uniform(-0.06, 0.06, len(y)),
               s=12, color=GREY, alpha=0.7)
    q1, med, q3 = np.percentile(y, [25, 50, 75])
    lo_w = y[y >= q1 - 1.5 * (q3 - q1)].min()
    hi_w = y[y <= q3 + 1.5 * (q3 - q1)].max()
    for v, lab, tx, ty in ((lo_w, "lowest value\nwithin 1.5 IQR", 19.2, 1.55),
                           (q1, "Q1 (25%)", 21.0, 1.72), (med, "median", 23.4, 1.72),
                           (q3, "Q3 (75%)", 25.4, 1.55), (hi_w, "highest value\nwithin 1.5 IQR", 26.6, 0.70)):
        note(ax, lab, (v, 1.26 if lab[0] in "QM" or lab == "median" else 1.02), (tx, ty))
    ax.annotate("", xy=(q1, 0.72), xytext=(q3, 0.72),
                arrowprops=dict(arrowstyle="<->", color=BLUE))
    ax.text((q1 + q3) / 2, 0.64, "IQR = Q3 - Q1", ha="center", fontsize=8, color=BLUE)
    ax.text(30.5, 1.18, "outlier:\nbeyond Q3 + 1.5 IQR", ha="center", fontsize=8, color=RED)
    ax.set_yticks([0.45, 1], ["raw values", "box plot"]); ax.set_ylim(0.2, 1.95)
    ax.set_xlabel("weight (g)")
    ax.set_title("A box plot summarises the raw values in five numbers")
    return fig


@figure("glossary", "scatter")
def fig_scatter():
    rng = np.random.default_rng(12)
    age = rng.uniform(4, 20, 60)
    w = 14 + 0.6 * age + rng.normal(0, 1.4, 60)
    fig, ax = plt.subplots(figsize=(6.2, 3.5))
    ax.scatter(age, w, color=BLUE, s=22)
    b = np.polyfit(age, w, 1)
    g = np.linspace(4, 20, 50)
    ax.plot(g, np.polyval(b, g), color=RED, lw=2)
    note(ax, "each dot is one mouse:\n(its age, its weight)", (age[0], w[0]), (5, 25.5))
    ax.set_xlabel("age (weeks)"); ax.set_ylabel("weight (g)")
    ax.set_title("A scatter plot shows a relationship before you measure it")
    return fig


@figure("glossary", "correlation")
def fig_correlation():
    rng = np.random.default_rng(13)
    fig, ax = plt.subplots(1, 6, figsize=(13, 2.4))
    x = rng.normal(0, 1, 150)
    for a, r in zip(ax[:5], (-0.9, -0.5, 0.0, 0.5, 0.9)):
        y = r * x + np.sqrt(1 - r * r) * rng.normal(0, 1, 150)
        a.scatter(x, y, s=6, color=BLUE)
        a.set_title(f"r = {np.corrcoef(x, y)[0, 1]:.2f}")
        a.set_xticks([]); a.set_yticks([])
    xx = rng.uniform(-2, 2, 150)
    yy = xx ** 2 + rng.normal(0, 0.2, 150)
    ax[5].scatter(xx, yy, s=6, color=RED)
    ax[5].set_title(f"r = {np.corrcoef(xx, yy)[0, 1]:.2f}\nbut clearly related")
    ax[5].set_xticks([]); ax[5].set_yticks([])
    return fig


# ============================================================================
# 3. Probability
# ============================================================================

@figure("glossary", "probability")
def fig_probability():
    rng = np.random.default_rng(14)
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    n = np.arange(1, 10001)
    for c in (BLUE, ORANGE, GREEN, PURPLE):
        flips = rng.integers(0, 2, 10000)
        ax.plot(n, np.cumsum(flips) / n, color=c, lw=1.2)
    ax.axhline(0.5, color=RED, ls="--", lw=1.5)
    ax.set_xscale("log"); ax.set_ylim(0, 1)
    ax.set_xlabel("number of flips (log scale)")
    ax.set_ylabel("proportion of heads so far")
    ax.set_title("Four sequences of coin flips: the proportion settles to 0.5")
    note(ax, "early on, anything happens", (3, 0.95), (12, 0.88))
    note(ax, "Pr(heads) = 0.5\n= the long-run value", (5000, 0.5), (300, 0.18), RED)
    return fig


@figure("glossary", "independence")
def fig_independence():
    rng = np.random.default_rng(15)
    a = rng.integers(0, 2, 20000)
    b_ind = rng.integers(0, 2, 20000)
    b_dep = a.copy()
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
    for i, (b, title) in enumerate(((b_ind, "two separate coins"),
                                    (b_dep, "two readings of the same thing"))):
        prod = a.mean() * b.mean()
        both = np.mean((a == 1) & (b == 1))
        ax[i].bar(["Pr(A) x Pr(B)", "Pr(A and B)\nactually"], [prod, both],
                  color=[GREY, BLUE if i == 0 else RED])
        for j, v in enumerate((prod, both)):
            ax[i].text(j, v + 0.01, f"{v:.3f}", ha="center")
        ax[i].set_ylim(0, 0.62)
        ax[i].set_title(title + ("\nindependent: product is right" if i == 0 else
                                 "\nnot independent: product is wrong"))
    return fig


@figure("glossary", "bayes")
def fig_bayes():
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.4), gridspec_kw=dict(width_ratios=[1.6, 1]))
    # left: all 10,000 people; disease prevalence 1%, test sensitivity 90%,
    # false positive rate 5%
    rows = [("healthy\n9,900", [495, 9405], [ORANGE, "#d1e5f0"]),
            ("diseased\n100", [90, 10], [RED, "#f4a582"])]
    for y, (lab, parts, cols) in enumerate(rows):
        left = 0
        for p_, c in zip(parts, cols):
            ax[0].barh(y, p_, left=left, color=c, edgecolor="white", height=0.6)
            left += p_
    ax[0].set_yticks([0, 1], [r[0] for r in rows])
    note(ax[0], "495 healthy test + (5% false alarms)", (250, 0.3), (1500, 0.62), ORANGE)
    note(ax[0], "90 of the 100 diseased test +", (45, 1.0), (1500, 1.32), RED)
    ax[0].set_ylim(-0.5, 1.6)
    ax[0].set_xlabel("people (out of 10,000 tested)")
    ax[0].set_title("Everyone tested: 1% have the disease")
    # right: only the positives
    ax[1].bar([0], [90], color=RED, width=0.5)
    ax[1].bar([0], [495], bottom=[90], color=ORANGE, width=0.5)
    ax[1].text(0.32, 45, "90 really ill", va="center", color=RED)
    ax[1].text(0.32, 90 + 495 / 2, "495 false alarms", va="center", color=ORANGE)
    ax[1].set_xlim(-0.5, 1.4); ax[1].set_xticks([0], ["585 positive tests"])
    ax[1].set_ylabel("people")
    ax[1].set_title("Among positives: Pr(disease | +) = 90/585 = 0.15")
    return fig


# ============================================================================
# 4. Distributions
# ============================================================================

@figure("glossary", "distribution")
def fig_distribution():
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.0))
    k = np.arange(0, 14)
    ax[0].bar(k, st.poisson.pmf(k, 4), color=BLUE)
    ax[0].bar([6], st.poisson.pmf(6, 4), color=RED)
    ax[0].set_title("pmf (discrete): bar height = Pr(Y = k)")
    note(ax[0], f"Pr(Y = 6) = {st.poisson.pmf(6, 4):.3f}", (6, st.poisson.pmf(6, 4)),
         (8, 0.15), RED)
    ax[0].set_xlabel("k (reads)")
    g = np.linspace(16, 32, 400)
    ax[1].plot(g, st.norm.pdf(g, 24, 2), color=BLUE, lw=2)
    gg = g[(g >= 22) & (g <= 26)]
    ax[1].fill_between(gg, st.norm.pdf(gg, 24, 2), color=RED, alpha=0.35)
    ax[1].set_title("pdf (continuous): AREA = probability")
    ax[1].text(24, 0.07, "Pr(22 ≤ Y ≤ 26)\n= 0.68", ha="center", fontsize=8.5,
               bbox=dict(facecolor="white", edgecolor="none", alpha=0.8))
    ax[1].set_xlabel("weight (g)"); ax[1].set_yticks([])
    ax[2].plot(g, st.norm.cdf(g, 24, 2), color=BLUE, lw=2)
    ax[2].axhline(0.5, color=GREY, ls=":"); ax[2].axvline(24, color=GREY, ls=":")
    note(ax[2], "F(24) = Pr(Y ≤ 24) = 0.5", (24, 0.5), (15.5, 0.8))
    ax[2].set_title("cdf: Pr(Y ≤ y), rises from 0 to 1")
    ax[2].set_xlabel("weight (g)")
    return fig


@figure("glossary", "binomial")
def fig_binomial():
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    k = np.arange(0, 11)
    for p, c, off in ((0.3, BLUE, -0.27), (0.5, ORANGE, 0), (0.8, GREEN, 0.27)):
        ax.bar(k + off, st.binom.pmf(k, 10, p), width=0.26, color=c,
               label=f"π = {p}: mean {10 * p:.0f}, var {10 * p * (1 - p):.1f}")
    ax.set_xticks(k); ax.set_xlabel("k = number of T cells among n = 10 cells")
    ax.set_ylabel("Pr(Y = k)")
    ax.set_title("Binomial(n = 10, π): counts out of a fixed total")
    ax.legend(fontsize=8)
    return fig


@figure("glossary", "poisson")
def fig_poisson():
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    k = np.arange(0, 22)
    for lam, c in ((1, BLUE), (4, ORANGE), (10, GREEN)):
        ax.plot(k, st.poisson.pmf(k, lam), "o-", color=c, ms=4,
                label=f"λ = {lam}: mean = variance = {lam}")
    ax.set_xlabel("k (events)"); ax.set_ylabel("Pr(Y = k)")
    ax.set_title("Poisson(λ): the spread grows with the mean")
    ax.legend(fontsize=8)
    return fig


@figure("glossary", "negative_binomial")
def fig_negative_binomial():
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    k = np.arange(0, 45)
    mu, phi = 10, 0.5
    r = 1 / phi
    ax[0].bar(k - 0.2, st.poisson.pmf(k, mu), width=0.4, color=GREY,
              label="Poisson(10): SD 3.2")
    ax[0].bar(k + 0.2, st.nbinom.pmf(k, r, r / (r + mu)), width=0.4, color=RED,
              label="Negative binomial(μ=10, φ=0.5): SD 7.7")
    ax[0].set_xlabel("read count"); ax[0].set_ylabel("Pr(Y = k)")
    ax[0].set_title("Same mean, far more spread (and more zeros)")
    ax[0].legend(fontsize=8)
    note(ax[0], "Pr(0): 0.028 vs 0.00005", (0.2, st.nbinom.pmf(0, r, r / (r + mu))), (14, 0.09), RED)

    rng = np.random.default_rng(16)
    means = np.exp(rng.uniform(0, 8, 400))
    var_nb = means + 0.2 * means ** 2
    obs = var_nb * np.exp(rng.normal(0, 0.35, 400))
    ax[1].scatter(means, obs, s=8, color=RED, alpha=0.5, label="simulated genes (φ = 0.2)")
    g = np.exp(np.linspace(0, 8, 100))
    ax[1].plot(g, g, color=GREY, lw=2, label="Poisson: var = μ")
    ax[1].plot(g, g + 0.2 * g ** 2, color="black", lw=2, ls="--",
               label="NB: var = μ + φμ², φ = 0.2")
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel("mean count μ"); ax[1].set_ylabel("variance")
    ax[1].set_title("Biological replicates: variance grows like μ²")
    ax[1].legend(fontsize=8)
    return fig


@figure("glossary", "normal")
def fig_normal():
    mu, sd = 24, 2
    g = np.linspace(16, 32, 500)
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    ax.plot(g, st.norm.pdf(g, mu, sd), color=BLUE, lw=2)
    for k, c, lab in ((3, "#d1e5f0", "99.7%"), (2, "#92c5de", "95%"), (1, "#4393c3", "68%")):
        gg = g[(g >= mu - k * sd) & (g <= mu + k * sd)]
        ax.fill_between(gg, st.norm.pdf(gg, mu, sd), color=c)
        yy = 0.205 + 0.03 * (k - 1)
        ax.annotate("", xy=(mu - k * sd, yy), xytext=(mu + k * sd, yy),
                    arrowprops=dict(arrowstyle="<->", color=GREY))
        ax.text(mu, yy + 0.005, f"μ ± {k}σ: {lab} of values", ha="center", fontsize=8.5,
                bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_ylim(0, 0.3)
    ax.set_xticks([mu + k * sd for k in range(-3, 4)],
                  [f"{mu + k * sd}\n(μ{k:+d}σ)" if k else f"{mu}\n(μ)" for k in range(-3, 4)])
    ax.set_yticks([])
    ax.set_title("Normal(μ = 24, σ = 2): 68-95-99.7 within 1-2-3 SDs")
    return fig


@figure("glossary", "zscore")
def fig_zscore():
    g = np.linspace(-4, 4, 400)
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    ax.plot(g, st.norm.pdf(g), color=BLUE, lw=2)
    gg = g[g <= 2]
    ax.fill_between(gg, st.norm.pdf(gg), color=BLUE, alpha=0.25)
    ax.axvline(2, color=RED, lw=2)
    ax.text(2.1, 0.3, "28 g mouse\nz = (28 - 24)/2 = 2", color=RED)
    ax.text(-0.3, 0.12, "Φ(2) = 0.977\nof mice are lighter", ha="center")
    ax.set_xticks(range(-4, 5), [f"z={z}\n{24 + 2 * z} g" for z in range(-4, 5)])
    ax.set_yticks([])
    ax.set_title("A z-score counts standard deviations from the mean")
    return fig


@figure("glossary", "lognormal")
def fig_lognormal():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
    g = np.linspace(0.01, 8, 600)
    ax[0].plot(g, st.lognorm.pdf(g, 0.9, scale=1), color=BLUE, lw=2)
    ax[0].axvline(1, color=ORANGE, lw=2, label="median = e^μ = 1.0")
    ax[0].axvline(np.exp(0.405), color=RED, lw=2, label="mean = e^(μ+σ²/2) = 1.5")
    ax[0].set_title("Log-normal: right-skewed and positive")
    ax[0].set_xlabel("y (for example a protein concentration)")
    ax[0].legend(fontsize=8); ax[0].set_yticks([])
    gl = np.linspace(-3, 3, 300)
    ax[1].plot(gl, st.norm.pdf(gl, 0, 0.9), color=GREEN, lw=2)
    ax[1].set_title("...its logarithm is a normal curve")
    ax[1].set_xlabel("log(y)"); ax[1].set_yticks([])
    return fig


@figure("glossary", "t_distribution")
def fig_t_distribution():
    g = np.linspace(-5, 5, 500)
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    ax.plot(g, st.norm.pdf(g), color="black", lw=2, label="normal (df = ∞): 1.96")
    for df, c in ((2, RED), (5, ORANGE), (30, BLUE)):
        ax.plot(g, st.t.pdf(g, df), color=c, lw=1.6,
                label=f"t, df = {df}: {st.t.ppf(0.975, df):.2f}")
    ax.set_title("t distributions have heavier tails; the 97.5% cut-off grows")
    ax.legend(fontsize=8, title="curve: value leaving 2.5% above", title_fontsize=8)
    ax.set_yticks([])
    return fig


@figure("glossary", "beta")
def fig_beta():
    g = np.linspace(0.001, 0.999, 400)
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    for a, b, c in ((1, 1, GREY), (2, 5, BLUE), (8, 2, RED), (0.5, 0.5, GREEN), (5, 5, ORANGE)):
        ax.plot(g, st.beta.pdf(g, a, b), color=c, lw=2,
                label=f"a={a}, b={b}: mean {a / (a + b):.2f}")
    ax.set_ylim(0, 4.5); ax.set_xlabel("value between 0 and 1")
    ax.set_title("Beta(a, b): flexible shapes for proportions")
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5)); ax.set_yticks([])
    return fig


# ============================================================================
# 5. Estimation
# ============================================================================

@figure("glossary", "sampling_distribution")
def fig_sampling_distribution():
    rng = np.random.default_rng(17)
    mu, sd, n = 20, 4, 12
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.2))
    g = np.linspace(6, 34, 300)
    ax[0].plot(g, st.norm.pdf(g, mu, sd), color=GREY, lw=2)
    ax[0].set_title("1. The population (unknown)")
    ax[0].set_yticks([])
    for i, c in enumerate((BLUE, ORANGE, GREEN)):
        s = rng.normal(mu, sd, n)
        ax[1].scatter(s, np.full(n, i), color=c, s=16)
        ax[1].scatter([s.mean()], [i], marker="|", s=400, color="black")
    ax[1].set_yticks([0, 1, 2], ["sample 1", "sample 2", "sample 3"])
    ax[1].set_title("2. Each experiment: 12 values, one mean (|)")
    means = rng.normal(mu, sd, (20000, n)).mean(axis=1)
    ax[2].hist(means, bins=60, density=True, color=BLUE, alpha=0.6)
    se = sd / np.sqrt(n)
    top = ax[2].get_ylim()[1]
    ax[2].set_ylim(0, top * 1.35)
    ax[2].annotate("", xy=(mu + se, top * 1.04), xytext=(mu, top * 1.04),
                   arrowprops=dict(arrowstyle="<->", color=RED, lw=1.5))
    ax[2].text(mu + se + 0.6, top * 1.02, f"SE = σ/√n = 4/√12 = {se:.2f}", color=RED, fontsize=8.5)
    ax[2].annotate("", xy=(mu + sd, st.norm.pdf(mu + sd, mu, sd) * 0 + top * 0.25),
                   xytext=(mu, top * 0.25), arrowprops=dict(arrowstyle="<->", color=GREY))
    ax[2].text(mu + sd + 0.5, top * 0.23, "population SD = 4", color=GREY, fontsize=8)
    ax[2].set_title("3. Means of 20,000 experiments")
    ax[2].set_xlim(6, 34); ax[2].set_yticks([])
    return fig


@figure("glossary", "sd_vs_se")
def fig_sd_vs_se():
    rng = np.random.default_rng(18)
    groups = {"control": rng.normal(20, 4, 10), "treated": rng.normal(24, 4, 10)}
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
    kinds = [("raw data", None), ("mean ± SD", "sd"), ("mean ± SE", "se"),
             ("mean ± 95% CI", "ci")]
    for a, (title, kind) in zip(ax, kinds):
        for i, (lab, y) in enumerate(groups.items()):
            c = (BLUE, RED)[i]
            m, s = y.mean(), y.std(ddof=1)
            if kind is None:
                a.scatter(np.full(10, i) + rng.uniform(-0.12, 0.12, 10), y, color=c, s=18)
                continue
            half = {"sd": s, "se": s / np.sqrt(10),
                    "ci": st.t.ppf(0.975, 9) * s / np.sqrt(10)}[kind]
            a.bar(i, m, color=c, alpha=0.35, width=0.6)
            a.errorbar(i, m, yerr=half, color="black", capsize=8, lw=2)
            a.text(i, m + half + 0.5, f"±{half:.1f}", ha="center", fontsize=8.5)
        a.set_xticks([0, 1], list(groups)); a.set_title(title)
    ax[0].set_ylabel("measurement")
    ax[1].text(0.5, 8.5, "SD: spread of the\nINDIVIDUAL values", ha="center", fontsize=8.5)
    ax[2].text(0.5, 8.5, "SE = SD/√n: precision\nof the MEAN (shorter)", ha="center",
               fontsize=8.5)
    ax[3].text(0.5, 8.5, "CI ≈ 2.26 × SE\nwith n = 10", ha="center", fontsize=8.5)
    fig.suptitle("Same data, three different error bars: a caption must say which one",
                 fontsize=11, fontweight="bold", y=1.03)
    return fig


@figure("glossary", "clt")
def fig_clt():
    rng = np.random.default_rng(19)
    fig, ax = plt.subplots(1, 4, figsize=(12.5, 2.8))
    g = np.linspace(-4, 4, 200)
    for a, n in zip(ax, (1, 2, 5, 30)):
        v = rng.exponential(1, (40000, n)).mean(axis=1)
        z = (v - 1) / (1 / np.sqrt(n))
        a.hist(z, bins=70, density=True, color=BLUE, alpha=0.6, range=(-4, 6))
        a.plot(g, st.norm.pdf(g), color=RED, lw=1.5)
        a.set_title(f"average of n = {n}\nskew = {st.skew(v):.2f}")
        a.set_yticks([]); a.set_xlim(-4, 6)
    ax[0].text(2.2, 0.5, "raw data:\nvery skewed", fontsize=8.5)
    ax[3].text(1.6, 0.35, "average of 30:\nnearly normal", fontsize=8.5, color=RED)
    return fig


@figure("glossary", "confidence_interval")
def fig_confidence_interval():
    rng = np.random.default_rng(20)
    mu, sd, n = 50, 10, 16
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    miss = 0
    for i in range(50):
        y = rng.normal(mu, sd, n)
        half = st.t.ppf(0.975, n - 1) * y.std(ddof=1) / np.sqrt(n)
        ok = abs(y.mean() - mu) <= half
        miss += not ok
        ax.plot([y.mean() - half, y.mean() + half], [i, i], color=BLUE if ok else RED,
                lw=2 if not ok else 1.3)
        ax.scatter(y.mean(), i, color=BLUE if ok else RED, s=10)
    ax.axvline(mu, color="black", ls="--")
    ax.set_yticks([]); ax.set_xlabel("value")
    ax.set_title(f"50 experiments, 50 intervals: {50 - miss} cover the truth (dashed), "
                 f"{miss} miss (red)")
    ax.set_ylim(-1, 53)
    ax.text(mu + 0.5, 50.5, "true μ = 50", fontsize=8.5)
    return fig


@figure("glossary", "likelihood")
def fig_likelihood():
    y = np.array([3, 5, 4])
    lam = np.linspace(1, 9, 300)
    ll = np.array([st.poisson.logpmf(y, l).sum() for l in lam])
    fig, ax = plt.subplots(figsize=(6.8, 3.3))
    ax.plot(lam, ll, color=BLUE, lw=2)
    ax.axvline(y.mean(), color=RED, ls="--")
    ax.scatter([y.mean()], [ll.max()], color=RED, zorder=3)
    note(ax, "maximum at λ = 4\n= the sample mean", (4, ll.max()), (4.6, ll.max() - 6.5), RED)
    ax.set_xlabel("candidate value of λ"); ax.set_ylabel("log-likelihood ℓ(λ)")
    ax.set_title("Which λ makes the counts 3, 5, 4 most probable?")
    return fig


# ============================================================================
# 6-7. Testing, many tests
# ============================================================================

@figure("glossary", "p_value")
def fig_p_value():
    g = np.linspace(-4, 4, 500)
    t = 2.5
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    ax.plot(g, st.norm.pdf(g), color=BLUE, lw=2)
    for side in (g >= t, g <= -t):
        ax.fill_between(g[side], st.norm.pdf(g[side]), color=RED, alpha=0.5)
    ax.axvline(t, color=RED, lw=1.5)
    ax.text(t + 0.1, 0.12, f"observed\nT = {t}", color=RED)
    p = 2 * st.norm.sf(t)
    ax.text(0, 0.2, f"distribution of T\nif H0 is true", ha="center")
    ax.text(-3.4, 0.05, f"p = red area\n= {p:.3f}", color=RED)
    ax.set_yticks([]); ax.set_xlabel("test statistic T")
    ax.set_title("A p-value is a tail area of the NULL distribution")
    return fig


@figure("glossary", "power")
def fig_power():
    g = np.linspace(-4, 7, 600)
    shift = 2.8
    crit = 1.96
    fig, ax = plt.subplots(figsize=(7.6, 3.4))
    ax.plot(g, st.norm.pdf(g), color=GREY, lw=2, label="if H0 true (no effect)")
    ax.plot(g, st.norm.pdf(g, shift), color=BLUE, lw=2, label="if the effect is real")
    ax.fill_between(g[g >= crit], st.norm.pdf(g[g >= crit], shift), color=BLUE, alpha=0.3)
    ax.fill_between(g[g >= crit], st.norm.pdf(g[g >= crit]), color=RED, alpha=0.6)
    ax.fill_between(g[g < crit], st.norm.pdf(g[g < crit], shift), color=ORANGE, alpha=0.25)
    ax.axvline(crit, color="black", ls="--")
    ax.set_ylim(0, 0.52)
    ax.text(crit - 0.1, 0.47, "<- keep H0", ha="right", fontsize=8.5)
    ax.text(crit + 0.1, 0.47, "reject H0 ->", ha="left", fontsize=8.5)
    note(ax, f"power = {st.norm.sf(crit, shift):.2f}\n(blue area)", (3.3, 0.2), (4.9, 0.3), BLUE)
    note(ax, f"β = {st.norm.cdf(crit, shift):.2f}: real effect missed\n(orange area)",
         (1.6, 0.06), (-3.9, 0.2), ORANGE)
    note(ax, "α = 0.025 (one tail):\nfalse alarm (red area)", (2.2, 0.02), (4.3, 0.1), RED)
    ax.set_yticks([]); ax.legend(fontsize=8, loc="upper left")
    ax.set_title("Power: the chance of landing in the rejection region when the effect is real")
    return fig


@figure("glossary", "bh")
def fig_bh():
    rng = np.random.default_rng(21)
    G = 60
    p = np.sort(np.concatenate([rng.uniform(0, 1, 45), rng.beta(0.3, 12, 15)]))
    j = np.arange(1, G + 1)
    line = j / G * 0.1
    passed = p <= line
    k = np.max(np.nonzero(passed)[0]) + 1 if passed.any() else 0
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    ax.scatter(j[:k], p[:k], color=RED, s=22, zorder=3, label=f"rejected ({k})")
    ax.scatter(j[k:], p[k:], color=GREY, s=18, label="not rejected")
    ax.plot(j, line, color=BLUE, lw=2, label="BH line: p ≤ (j/G)·α")
    ax.axvline(k + 0.5, color=RED, ls=":")
    ax.set_xlim(0, 30); ax.set_ylim(0, 0.12)
    ax.set_xlabel("rank j (smallest p first)"); ax.set_ylabel("p-value")
    ax.set_title("Benjamini-Hochberg: reject everything up to the last point under the line")
    ax.legend(fontsize=8)
    return fig


# ============================================================================
# 8. Models
# ============================================================================

@figure("glossary", "regression")
def fig_regression():
    rng = np.random.default_rng(22)
    x = rng.uniform(4, 20, 25)
    y = 14 + 0.6 * x + rng.normal(0, 1.5, 25)
    b1, b0 = np.polyfit(x, y, 1)
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.vlines(x, b0 + b1 * x, y, color=ORANGE, lw=1.2, label="residuals $e_i = y_i - \\hat y_i$")
    ax.scatter(x, y, color=BLUE, s=24, zorder=3, label="data")
    g = np.linspace(4, 20, 50)
    ax.plot(g, b0 + b1 * g, color=RED, lw=2,
            label=f"fitted line: {b0:.1f} + {b1:.2f}x")
    ax.set_xlabel("age (weeks)"); ax.set_ylabel("weight (g)")
    ax.set_title("Least squares chooses the line with the smallest sum of squared residuals")
    ax.legend(fontsize=8)
    return fig


@figure("glossary", "interaction")
def fig_interaction():
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3), sharey=True)
    xs = [0, 1]
    for a, (wt, ko, title) in zip(ax, ((( 10, 14), (12, 16), "no interaction: parallel"),
                                       ((10, 14), (12, 12), "interaction: drug only works in wild type"))):
        a.plot(xs, wt, "o-", color=BLUE, lw=2, label="wild type")
        a.plot(xs, ko, "s-", color=RED, lw=2, label="knockout")
        a.set_xticks(xs, ["placebo", "drug"]); a.set_title(title)
    ax[0].set_ylabel("outcome"); ax[0].legend(fontsize=8)
    return fig


@figure("glossary", "mixed_model")
def fig_mixed_model():
    rng = np.random.default_rng(23)
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    t = np.arange(0, 6)
    for i in range(6):
        b = rng.normal(0, 2.5)
        y = 20 + b + 0.8 * t + rng.normal(0, 0.6, len(t))
        c = plt.cm.tab10(i)
        ax.plot(t, y, "o-", color=c, alpha=0.8, ms=4)
        ax.plot(t, 20 + b + 0.8 * t, color=c, lw=0.8, ls=":")
    ax.plot(t, 20 + 0.8 * t, color="black", lw=3, label="population line (β0 + β1 t)")
    ax.set_xlabel("week"); ax.set_ylabel("measurement")
    ax.set_title("Mixed model: each mouse has its own baseline $b_i$")
    ax.legend(fontsize=8)
    return fig


@figure("glossary", "shrinkage")
def fig_shrinkage():
    rng = np.random.default_rng(24)
    G = 25
    truth = rng.normal(0, 1, G)
    se = rng.uniform(0.3, 2.0, G)
    raw = truth + rng.normal(0, se)
    tau2 = 1.0
    w = tau2 / (tau2 + se ** 2)
    shr = w * raw
    fig, ax = plt.subplots(figsize=(7.4, 3.6))
    for i in range(G):
        ax.annotate("", xy=(shr[i], se[i]), xytext=(raw[i], se[i]),
                    arrowprops=dict(arrowstyle="->", color=GREY, lw=0.8))
    ax.scatter(raw, se, color=RED, s=22, label="raw estimate per gene")
    ax.scatter(shr, se, color=BLUE, s=22, label="shrunken estimate")
    ax.axvline(0, color="black", ls=":")
    ax.set_xlabel("estimated effect"); ax.set_ylabel("standard error (noisier ↑)")
    ax.set_title("Shrinkage: noisy estimates move furthest towards the centre")
    ax.legend(fontsize=8)
    return fig


# ============================================================================
# 9. Many measurements per sample
# ============================================================================

@figure("glossary", "pca")
def fig_pca():
    rng = np.random.default_rng(25)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    X = rng.multivariate_normal([0, 0], [[3, 2.2], [2.2, 2.2]], 300)
    ax[0].scatter(X[:, 0], X[:, 1], s=8, color=BLUE, alpha=0.5)
    vals, vecs = np.linalg.eigh(np.cov(X.T))
    for v, l, c, lab in ((vecs[:, 1], vals[1], RED, "PC1"), (vecs[:, 0], vals[0], ORANGE, "PC2")):
        ax[0].annotate("", xy=v * 2 * np.sqrt(l), xytext=(0, 0),
                       arrowprops=dict(arrowstyle="-|>", color=c, lw=2.5))
        ax[0].text(*(v * 2.4 * np.sqrt(l)), lab, color=c, fontweight="bold",
                   bbox=dict(facecolor="white", edgecolor=c, pad=1.5))
    ax[0].set_aspect("equal"); ax[0].set_title("PC1 = direction of greatest spread")
    ax[0].set_xlabel("gene A"); ax[0].set_ylabel("gene B")
    G = 500
    grp = np.repeat([0, 1, 2], 20)
    Y = rng.normal(0, 1, (60, G))
    Y[grp == 1, :40] += 1.5
    Y[grp == 2, 40:80] += 1.5
    Y -= Y.mean(0)
    U, S, Vt = np.linalg.svd(Y, full_matrices=False)
    for gi, c in zip(range(3), (BLUE, RED, GREEN)):
        ax[1].scatter(U[grp == gi, 0] * S[0], U[grp == gi, 1] * S[1], color=c, s=18,
                      label=f"group {gi + 1}")
    ve = S ** 2 / (S ** 2).sum()
    ax[1].set_xlabel(f"PC1 ({ve[0]:.0%} of variance)")
    ax[1].set_ylabel(f"PC2 ({ve[1]:.0%})")
    ax[1].set_title("60 samples x 500 genes, shown in 2 dimensions")
    ax[1].legend(fontsize=8)
    return fig


@figure("glossary", "clustering")
def fig_clustering():
    rng = np.random.default_rng(26)
    from scipy.cluster.vq import kmeans2
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
    real = np.vstack([rng.normal(c, 0.5, (60, 2)) for c in ((0, 0), (3, 0), (1.5, 2.5))])
    noise = rng.normal(0, 1, (180, 2))
    for a, X, t in ((ax[0], real, "3 real groups: clustering finds them"),
                    (ax[1], noise, "NO groups: clustering still returns 3")):
        _, lab = kmeans2(X, 3, seed=1, minit="++")
        for k, c in zip(range(3), (BLUE, RED, GREEN)):
            a.scatter(X[lab == k, 0], X[lab == k, 1], s=10, color=c)
        a.set_title(t); a.set_xticks([]); a.set_yticks([])
    return fig


@figure("glossary", "batch_effect")
def fig_batch_effect():
    rng = np.random.default_rng(27)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    for a, confounded in zip(ax, (False, True)):
        for batch, shift in ((0, 0.0), (1, 3.0)):
            for cond, mk in ((0, "o"), (1, "^")):
                n = 10 if not confounded else (18 if batch == cond else 2)
                pts = rng.normal([shift + 0.8 * cond, 0.8 * cond], 0.6, (n, 2))
                a.scatter(pts[:, 0], pts[:, 1], marker=mk, s=28,
                          color=(BLUE, ORANGE)[batch],
                          label=f"batch {batch + 1}, {'treated' if cond else 'control'}")
        a.set_xlabel("PC1"); a.set_ylabel("PC2")
    ax[0].set_title("Balanced: both conditions in both batches")
    ax[1].set_title("Confounded: batch = condition, cannot separate them")
    ax[0].legend(fontsize=7, loc="upper left")
    return fig


# ============================================================================
# 10-11. Time and causes; prediction
# ============================================================================

@figure("glossary", "kaplan_meier")
def fig_kaplan_meier():
    rng = np.random.default_rng(28)
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    for rate, c, lab in ((0.08, BLUE, "low-risk group"), (0.2, RED, "high-risk group")):
        T = rng.exponential(1 / rate, 60)
        C = rng.uniform(2, 15, 60)
        t = np.minimum(T, C); e = T <= C
        order = np.argsort(t)
        t, e = t[order], e[order]
        s, surv, times = 1.0, [1.0], [0.0]
        at_risk = len(t)
        for ti, ei in zip(t, e):
            if ei:
                s *= 1 - 1 / at_risk
            times.append(ti); surv.append(s)
            at_risk -= 1
        ax.step(times, surv, where="post", color=c, lw=2, label=lab)
        cens = [(ti, sv) for ti, ei, sv in zip(t, e, surv[1:]) if not ei]
        ax.scatter([x for x, _ in cens], [y for _, y in cens], marker="|", s=80, color=c)
    ax.set_xlabel("years since diagnosis"); ax.set_ylabel("fraction event-free")
    ax.set_title("Kaplan-Meier curves; ticks mark censored patients")
    ax.legend(fontsize=8); ax.set_ylim(0, 1.03)
    return fig


@figure("glossary", "overfitting")
def fig_overfitting():
    rng = np.random.default_rng(29)
    x = np.sort(rng.uniform(0, 1, 18))
    f = lambda z: np.sin(2 * np.pi * z)
    y = f(x) + rng.normal(0, 0.3, 18)
    xt = rng.uniform(0, 1, 400)
    yt = f(xt) + rng.normal(0, 0.3, 400)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.4))
    g = np.linspace(0, 1, 300)
    ax[0].scatter(x, y, color="black", s=18, zorder=3)
    for deg, c in ((1, BLUE), (3, GREEN), (12, RED)):
        b = np.polyfit(x, y, deg)
        ax[0].plot(g, np.clip(np.polyval(b, g), -2.5, 2.5), color=c, lw=1.8,
                   label=f"degree {deg}")
    ax[0].set_ylim(-2, 2); ax[0].legend(fontsize=8)
    ax[0].set_title("Too simple, about right, too flexible")
    degs = range(1, 14)
    tr, te = [], []
    for d in degs:
        b = np.polyfit(x, y, d)
        tr.append(np.mean((np.polyval(b, x) - y) ** 2))
        te.append(np.mean((np.polyval(b, xt) - yt) ** 2))
    ax[1].plot(degs, tr, "o-", color=BLUE, label="error on the training data")
    ax[1].plot(degs, te, "o-", color=RED, label="error on new data")
    ax[1].set_yscale("log"); ax[1].set_xlabel("model flexibility (polynomial degree)")
    ax[1].set_title("Training error keeps falling; new-data error turns up")
    ax[1].legend(fontsize=8)
    return fig


# ============================================================================
# Topic pages 0.1-0.12 (docs/topics/basics-*)
# ============================================================================

@figure("stats", "variable_types")
def fig_variable_types():
    rng = np.random.default_rng(40)
    fig, ax = plt.subplots(1, 6, figsize=(15, 2.8))
    ax[0].hist(rng.normal(24, 2, 300), bins=25, color=BLUE, alpha=0.7)
    ax[0].set_title("continuous\nweight (g), any value")
    k = np.arange(0, 20)
    ax[1].bar(k, np.bincount(rng.negative_binomial(3, 3 / 9, 300), minlength=20)[:20],
              color=ORANGE)
    ax[1].set_title("count\nreads: 0, 1, 2, ...")
    ax[2].bar(["0", "1"], [120, 180], color=[GREY, GREEN])
    ax[2].set_title("binary\nresponded: 0 or 1")
    ax[3].bar(["T", "B", "mono", "NK"], [140, 60, 70, 30], color=PURPLE)
    ax[3].set_title("categorical\ncell type, no order")
    ax[4].bar(["I", "II", "III"], [90, 130, 80], color=RED)
    ax[4].set_title("ordinal\ntumour grade, ordered")
    ax[5].bar(["s1", "s2", "s3"], [0.5, 0.3, 0.6], color=BLUE)
    ax[5].bar(["s1", "s2", "s3"], [0.5, 0.7, 0.4], bottom=[0.5, 0.3, 0.6], color=ORANGE)
    ax[5].set_title("compositional\nshares sum to 1")
    for a in ax:
        a.set_yticks([])
    return fig


@figure("stats", "variance_rules")
def fig_variance_rules():
    rng = np.random.default_rng(41)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.3))
    x = rng.normal(0, 2, 6000)
    ax[0].hist(x, bins=60, density=True, alpha=0.55, color=BLUE, label=f"X: SD {x.std():.1f}")
    ax[0].hist(3 * x, bins=60, density=True, alpha=0.45, color=RED,
               label=f"3X: SD {(3 * x).std():.1f}, var x 9")
    ax[0].set_title("Rescaling: Var(aX) = a² Var(X), here a = 3")
    ax[0].set_ylim(0, ax[0].get_ylim()[1] * 1.3)
    ax[0].legend(fontsize=8, loc="upper right"); ax[0].set_yticks([])
    y_ind = rng.normal(0, 2, 6000)
    y_dep = 0.8 * x + 0.6 * rng.normal(0, 2, 6000)
    for y, c, lab in ((y_ind, BLUE, "independent: Var adds (8)"),
                      (y_dep, RED, "positively correlated: bigger")):
        tot = x + y
        ax[1].hist(tot, bins=60, density=True, alpha=0.45, color=c,
                   label=f"X + Y, {lab}: var {tot.var():.1f}")
    ax[1].set_title("Adding: Var(X+Y) = Var X + Var Y + 2 Cov(X,Y)")
    ax[1].set_ylim(0, ax[1].get_ylim()[1] * 1.45)
    ax[1].legend(fontsize=8, loc="upper center"); ax[1].set_yticks([])
    return fig


@figure("stats", "uniform_pvalues")
def fig_uniform_pvalues():
    rng = np.random.default_rng(42)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.2))
    p_null = 2 * st.norm.sf(np.abs(rng.normal(0, 1, 10000)))
    p_mix = 2 * st.norm.sf(np.abs(np.concatenate([rng.normal(0, 1, 8000),
                                                   rng.normal(3, 1, 2000)])))
    ax[0].hist(p_null, bins=20, color=BLUE, alpha=0.7, edgecolor="white")
    ax[0].axhline(500, color=RED, ls="--")
    ax[0].set_title("10,000 tests, NO real effects: flat")
    ax[0].set_ylim(0, 700)
    ax[0].text(0.5, 620, "each bin ~ 500: p is uniform", ha="center", color=RED, fontsize=8.5)
    ax[1].hist(p_mix, bins=20, color=GREEN, alpha=0.7, edgecolor="white")
    ax[1].set_title("20% real effects: a spike near 0 on a flat floor")
    for a in ax:
        a.set_xlabel("p-value")
    return fig


@figure("stats", "averaging_cancels")
def fig_averaging_cancels():
    rng = np.random.default_rng(43)
    sigma = 4
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.3))
    for n, c in ((1, GREY), (4, BLUE), (16, ORANGE), (64, RED)):
        m = rng.normal(20, sigma, (20000, n)).mean(axis=1)
        ax[0].hist(m, bins=80, density=True, histtype="step", lw=2, color=c,
                   label=f"mean of {n}: SD {m.std():.2f}")
    ax[0].set_title("Averages of more values cluster more tightly")
    ax[0].legend(fontsize=8); ax[0].set_yticks([]); ax[0].set_xlabel("value of the average")
    ns = np.array([1, 2, 4, 8, 16, 32, 64, 128])
    obs = [rng.normal(20, sigma, (8000, n)).mean(axis=1).std() for n in ns]
    ax[1].plot(ns, obs, "o", color=RED, label="measured SD of the average")
    g = np.linspace(1, 128, 200)
    ax[1].plot(g, sigma / np.sqrt(g), color=BLUE, lw=2, label=r"$\sigma/\sqrt{n}$, eq. (0.28)")
    ax[1].set_xscale("log", base=2); ax[1].set_xlabel("n (values averaged)")
    ax[1].set_ylabel("standard error")
    ax[1].set_title("Quadruple n, halve the standard error")
    ax[1].legend(fontsize=8)
    return fig


@figure("stats", "n_not_fraction")
def fig_n_not_fraction():
    n = np.array([10, 30, 100, 300, 1000, 3000])
    sigma = 1.0
    fig, ax = plt.subplots(figsize=(7, 3.3))
    for N, c, lab in ((3.3e8, BLUE, "USA, N = 330 million"), (4e5, RED, "Iceland, N = 400,000"),
                      (5000, ORANGE, "a town, N = 5,000")):
        se = sigma / np.sqrt(n) * np.sqrt((N - n) / (N - 1))
        ax.plot(n, se, "o-", color=c, lw=2, label=lab, alpha=0.85)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("sample size n"); ax.set_ylabel(r"SE, in units of $\sigma$")
    ax.set_title("SE depends on n; the population size barely matters")
    ax.legend(fontsize=8)
    note(ax, "the town's curve drops once\nn is a large share of N", (3000, 0.0117), (60, 0.022), ORANGE)
    return fig


@figure("stats", "dependence_se")
def fig_dependence_se():
    rng = np.random.default_rng(44)
    n_units, m = 5, 20
    rhos = np.array([0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7])
    true, claimed = [], []
    for rho in rhos:
        means, cl = [], []
        for _ in range(3000):
            u = rng.normal(0, np.sqrt(rho), n_units)
            y = np.repeat(u, m) + rng.normal(0, np.sqrt(1 - rho), n_units * m)
            means.append(y.mean()); cl.append(y.std(ddof=1) / np.sqrt(len(y)))
        true.append(np.std(means)); claimed.append(np.mean(cl))
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.plot(rhos, true, "o-", color=RED, lw=2, label="true SE (spread across repeat experiments)")
    ax.plot(rhos, claimed, "s--", color=BLUE, lw=2, label="s / √(100): what the formula claims")
    ax.set_xlabel("intraclass correlation ρ (5 mice x 20 cells)")
    ax.set_ylabel("standard error")
    ax.set_title("With correlated cells, s/√(rows) is far too small")
    ax.legend(fontsize=8)
    return fig


@figure("stats", "ci_two_nonsig")
def fig_ci_two_nonsig():
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    for y, (est, lo, hi), c, lab in ((1, (0.1, -0.2, 0.4), BLUE, "rules out anything large"),
                                     (0, (2.5, -0.5, 5.5), RED, "large effect still plausible")):
        ax.plot([lo, hi], [y, y], color=c, lw=4)
        ax.scatter([est], [y], color="black", zorder=3, s=40)
        ax.text(hi + 0.15, y, f"{est} ({lo}, {hi}): {lab}", va="center", fontsize=8.5)
    ax.axvline(0, color=GREY, ls="--")
    ax.set_yticks([]); ax.set_xlim(-1, 10.5); ax.set_ylim(-0.6, 1.6)
    ax.set_xlabel("difference")
    ax.set_title("Both cross zero (p > 0.05). Only the width tells them apart.")
    return fig


@figure("stats", "multiple_testing")
def fig_multiple_testing():
    rng = np.random.default_rng(45)
    p = rng.uniform(0, 1, 20000)
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    ax.hist(p, bins=40, color=GREY, alpha=0.6, edgecolor="white")
    ax.hist(p[p < 0.05], bins=2, color=RED, alpha=0.8, edgecolor="white")
    ax.set_xlabel("p-value"); ax.set_ylabel("number of genes")
    ax.set_title(f"20,000 genes, none truly changed: {np.sum(p < 0.05):,} have p < 0.05")
    ax.set_ylim(0, 720)
    note(ax, "all of these are\nfalse positives", (0.035, 470), (0.12, 640), RED)
    return fig


@figure("stats", "confounding_example")
def fig_confounding_example():
    rng = np.random.default_rng(46)
    n = 300
    sev = rng.normal(0, 1, n)
    dose = 1.0 * sev + rng.normal(0, 0.7, n)            # sicker -> more drug
    marker = 2.0 * sev + 0.0 * dose + rng.normal(0, 1, n)  # drug does nothing
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
    b = np.polyfit(dose, marker, 1)
    sc = ax[0].scatter(dose, marker, c=sev, cmap="coolwarm", s=12)
    g = np.linspace(dose.min(), dose.max(), 50)
    ax[0].plot(g, np.polyval(b, g), color="black", lw=2)
    ax[0].set_title(f"Ignoring severity: slope {b[0]:.2f} (true effect 0)")
    ax[0].set_xlabel("drug dose"); ax[0].set_ylabel("marker")
    plt.colorbar(sc, ax=ax[0], label="severity")
    Xd = np.column_stack([np.ones(n), dose, sev])
    coef = np.linalg.lstsq(Xd, marker, rcond=None)[0]
    # "Holding severity fixed" = remove what severity explains from BOTH
    # variables, then look at what is left (Frisch-Waugh-Lovell).
    S = np.column_stack([np.ones(n), sev])
    r_dose = dose - S @ np.linalg.lstsq(S, dose, rcond=None)[0]
    r_mark = marker - S @ np.linalg.lstsq(S, marker, rcond=None)[0]
    ax[1].scatter(r_dose, r_mark, s=12, color=GREY, alpha=0.7)
    bb = np.polyfit(r_dose, r_mark, 1)
    gg = np.linspace(r_dose.min(), r_dose.max(), 20)
    ax[1].plot(gg, np.polyval(bb, gg), color="black", lw=2)
    ax[1].set_title(f"Severity removed from both: slope {coef[1]:.2f}")
    ax[1].set_xlabel("dose, after removing severity")
    ax[1].set_ylabel("marker, after removing severity")
    return fig


# ============================================================================
# Topic figures: one or more per topic page (group "topics")
# ============================================================================

@figure("topics", "t01_design_effect")
def fig_t01_design_effect():
    m = np.arange(1, 501)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    for rho, c in zip((0.01, 0.05, 0.2), (GREEN, ORANGE, RED)):
        ax[0].plot(m, np.sqrt(1 + (m - 1) * rho), color=c, lw=2, label=f"ICC $\\rho$ = {rho}")
    ax[0].set_xlabel("measurements per unit $m$ (e.g. cells per donor)")
    ax[0].set_ylabel("naive SE is too small by this factor")
    ax[0].set_title("Design effect: $\\sqrt{1 + (m-1)\\rho}$, eq. (1.8)")
    ax[0].legend()
    note(ax[0], "500 cells, $\\rho$ = 0.05:\nSE 5.1x too small", (500, np.sqrt(1 + 499 * .05)),
         (330, 2.3), ORANGE)
    # right: variance of the grand mean vs m for fixed n, eq. (1.5)
    sb2, se2, n = 1.0, 4.0, 4
    ax[1].plot(m[:60], sb2 / n + se2 / (n * m[:60]), color=BLUE, lw=2,
               label="true Var of the mean, (1.5)")
    ax[1].plot(m[:60], (sb2 + se2) / (n * m[:60]), color=RED, lw=2, ls="--",
               label="naive $\\sigma^2/(nm)$")
    ax[1].axhline(sb2 / n, color=GREY, ls=":")
    note(ax[1], "floor $\\sigma_b^2/n$ = 0.25:\nmore cells never go below it",
         (45, sb2 / n), (18, 0.62))
    ax[1].set_xlabel("measurements per unit $m$ ($n$ = 4 donors)")
    ax[1].set_ylabel("variance of the overall mean")
    ax[1].set_title("More cells help, then stop helping")
    ax[1].legend(loc="upper right")
    return fig


@figure("topics", "t02_scales")
def fig_t02_scales():
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
    y = np.linspace(0, 40, 400)
    for c, col in zip((0.1, 1, 5), (RED, BLUE, GREEN)):
        ax[0].plot(y, np.log2(y + c), color=col, lw=2, label=f"$\\log_2(y + {c})$")
    ax[0].set_xlabel("raw count $y$"); ax[0].set_ylabel("transformed value")
    ax[0].set_title("(2.2): the pseudocount shapes the low end")
    ax[0].legend()
    note(ax[0], "small $c$ pushes zeros\nfar below the 1s", (0.3, np.log2(0.1)), (12, -1.5), RED)
    x = np.linspace(-200, 2000, 500)
    for c, col in zip((5, 150), (PURPLE, ORANGE)):
        ax[1].plot(x, np.arcsinh(x / c), color=col, lw=2, label=f"arcsinh(y / {c})")
    xp = x[x > 0]
    ax[1].plot(xp, np.log(2 * xp / 5), color=GREY, ls=":", label="ln(2y/5): log for large y")
    ax[1].axvline(0, color="black", lw=0.6)
    ax[1].set_xlabel("intensity $y$ (can be negative)")
    ax[1].set_title("(2.5): arcsinh = linear near 0, log far out")
    ax[1].legend(fontsize=8)
    b = np.linspace(0.005, 0.995, 300)
    ax[2].plot(b, np.log2(b / (1 - b)), color=BLUE, lw=2)
    ax[2].axhline(0, color=GREY, lw=0.6); ax[2].axvline(0.5, color=GREY, lw=0.6)
    ax[2].set_xlabel("beta value $\\beta$ (fraction methylated)")
    ax[2].set_ylabel("M-value")
    ax[2].set_title("(2.4): M-value spreads out the ends")
    note(ax[2], "0.99 -> M = 6.6", (0.99, 6.6), (0.45, 5), BLUE)
    return fig


@figure("topics", "t03_mean_variance")
def fig_t03_mean_variance():
    rng = np.random.default_rng(3)
    G, n, phi = 1500, 6, 0.15
    mu = np.exp(rng.uniform(np.log(0.5), np.log(5000), G))
    lam = rng.gamma(1 / phi, mu[:, None] * phi, (G, n))
    y = rng.poisson(lam)
    m, v = y.mean(1), y.var(1, ddof=1)
    ok = (m > 0) & (v > 0)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
    ax[0].scatter(m[ok], v[ok], s=4, color=GREY, alpha=0.5, label="one gene (6 replicates)")
    g = np.logspace(np.log10(0.5), np.log10(5000), 100)
    ax[0].plot(g, g, color=BLUE, lw=2, label="Poisson: $s^2 = \\bar y$")
    ax[0].plot(g, g + phi * g ** 2, color=RED, lw=2, label=f"NB: $\\bar y + {phi}\\,\\bar y^2$")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("gene mean $\\bar y_g$"); ax[0].set_ylabel("gene variance $s_g^2$")
    ax[0].set_title("The assay's fingerprint, (3.6)")
    ax[0].legend(fontsize=8)
    base = rng.normal(0, 1, 50)
    fr = np.linspace(0, 0.49, 50)
    sd, mad = [], []
    for f in fr:
        z = base.copy(); k = int(round(f * 50)); z[:k] = 25
        sd.append(z.std(ddof=1)); mad.append(1.4826 * np.median(np.abs(z - np.median(z))))
    ax[1].plot(100 * fr, sd, color=RED, lw=2, label="SD")
    ax[1].plot(100 * fr, mad, color=BLUE, lw=2, label="rescaled MAD, (3.4)")
    ax[1].axhline(1, color=GREY, ls=":")
    ax[1].set_xlabel("% of the 50 values replaced by an outlier (25)")
    ax[1].set_ylabel("estimated spread (truth = 1)")
    ax[1].set_title("One bad value ruins the SD, not the MAD")
    ax[1].legend()
    return fig


@figure("topics", "t05_bootstrap")
def fig_t05_bootstrap():
    rng = np.random.default_rng(5)
    y = rng.lognormal(2, 0.8, 25)
    B = 5000
    boot = np.median(rng.choice(y, (B, y.size), replace=True), axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    ax[0].hist(boot, bins=40, color=BLUE, alpha=0.7)
    ax[0].axvline(np.median(y), color="black", lw=2, label=f"sample median {np.median(y):.1f}")
    ax[0].axvspan(lo, hi, color=ORANGE, alpha=0.2, label=f"95% percentile CI [{lo:.1f}, {hi:.1f}]")
    ax[0].set_xlabel("median of a resample"); ax[0].set_ylabel("resamples")
    ax[0].set_title("Bootstrap: resample the 25 values 5000 times")
    ax[0].legend(fontsize=8)
    # right: resampling cells vs donors
    n_d, m = 5, 200
    widths_cell, widths_donor = [], []
    for rep in range(200):
        b = rng.normal(0, 1, n_d)
        cells = b[:, None] + rng.normal(0, 1, (n_d, m))
        flat_ = cells.ravel()
        bc = rng.choice(flat_, (400, flat_.size)).mean(1)
        idx = rng.integers(0, n_d, (400, n_d))
        bd = cells[idx].reshape(400, -1).mean(1)
        widths_cell.append(np.diff(np.percentile(bc, [2.5, 97.5]))[0])
        widths_donor.append(np.diff(np.percentile(bd, [2.5, 97.5]))[0])
    ax[1].hist(widths_cell, bins=25, color=RED, alpha=0.7, label="resampling cells")
    ax[1].hist(widths_donor, bins=25, color=GREEN, alpha=0.7, label="resampling donors")
    ax[1].axvline(2 * 1.96 * 1 / np.sqrt(n_d), color="black", ls="--",
                  label="width needed (donor SD / $\\sqrt{5}$)")
    ax[1].set_xlabel("width of the 95% bootstrap CI for the mean")
    ax[1].set_title("5 donors x 200 cells: resample the donors")
    ax[1].legend(fontsize=8)
    return fig


@figure("topics", "t06_type_m")
def fig_t06_type_m():
    rng = np.random.default_rng(6)
    theta, se = 0.5, 1.0
    est = rng.normal(theta, se, 20000)
    sig = np.abs(est) > 1.96 * se
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    bins = np.linspace(-4, 5, 90)
    ax.hist(est[~sig], bins=bins, color=GREY, alpha=0.6, label="not significant")
    ax.hist(est[sig & (est > 0)], bins=bins, color=RED, alpha=0.8, label="significant, right sign")
    ax.hist(est[sig & (est < 0)], bins=bins, color=PURPLE, alpha=0.8, label="significant, WRONG sign")
    ax.axvline(theta, color="black", lw=2)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    note(ax, "true effect 0.5", (theta, ax.get_ylim()[1] * 0.95), (-2.6, ax.get_ylim()[1] * 0.9))
    typem = np.abs(est[sig]).mean() / theta
    types = (est[sig] < 0).mean()
    ax.set_title(f"Power {sig.mean():.0%}: significant estimates average {typem:.1f}x the truth "
                 f"(Type M), {types:.0%} have the wrong sign (Type S)")
    ax.set_xlabel("estimate $\\hat\\theta$ from one experiment (SE = 1)")
    ax.set_ylabel("experiments")
    ax.legend(fontsize=8)
    return fig


@figure("topics", "t07_welch")
def fig_t07_welch():
    rng = np.random.default_rng(7)
    ratios = [1, 1.5, 2, 3, 4]
    n1, n2, R = 5, 20, 4000
    res = {"Student (pooled)": [], "Welch": [], "Mann-Whitney": []}
    for r in ratios:
        a = rng.normal(0, r, (R, n1)); b = rng.normal(0, 1, (R, n2))
        res["Student (pooled)"].append((st.ttest_ind(a, b, axis=1).pvalue < .05).mean())
        res["Welch"].append((st.ttest_ind(a, b, axis=1, equal_var=False).pvalue < .05).mean())
        res["Mann-Whitney"].append((st.mannwhitneyu(a, b, axis=1).pvalue < .05).mean())
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    for (k, v), c in zip(res.items(), (RED, BLUE, ORANGE)):
        ax.plot(ratios, v, "o-", color=c, lw=2, label=k)
    ax.axhline(0.05, color="black", ls="--", lw=1)
    ax.set_ylim(0.02, None)
    ax.text(3.1, 0.032, "nominal 5% (dashed)", fontsize=8.5)
    ax.set_xlabel("SD of the small group (n = 5) / SD of the large group (n = 20)")
    ax.set_ylabel("false positive rate (no true difference)")
    ax.set_title("Unequal spread + unequal n: only Welch keeps its 5%")
    ax.legend()
    return fig


@figure("topics", "t08_pvalue_histograms")
def fig_t08_pvalue_histograms():
    rng = np.random.default_rng(8)
    G = 10000
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.4), sharey=True)
    null = rng.uniform(size=G)
    z = np.r_[rng.normal(0, 1, 8000), rng.normal(3, 1, 2000)]
    mix = 2 * st.norm.sf(np.abs(z))
    bad = st.norm.sf(rng.normal(0.4, 1, G))  # one-sided, miscalibrated null
    for a, p, title, c in zip(ax, (null, mix, bad),
                              ("All null: flat", "80% null + 20% real: flat + spike",
                               "Broken null: hill, not flat"), (GREY, BLUE, RED)):
        a.hist(p, bins=20, color=c, alpha=0.75)
        a.axhline(G / 20 * (0.8 if a is ax[1] else 1), color="black", ls="--", lw=1)
        a.set_title(title); a.set_xlabel("p-value")
    ax[0].set_ylabel("number of genes (of 10,000)")
    lam = 0.5
    pi0 = (mix > lam).mean() / (1 - lam)
    ax[1].text(0.35, G / 20 * 0.8 + 250, f"height of the flat part gives\n$\\hat\\pi_0$ = {pi0:.2f} (8.9)",
               fontsize=8.5)
    return fig


@figure("topics", "t09_depth_vs_reps")
def fig_t09_depth_vs_reps():
    mu = np.logspace(-0.5, 3, 200)
    lam, phi, alpha = np.log(1.5), 0.1, 0.05
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    for n, c in zip((3, 5, 10, 20), (RED, ORANGE, BLUE, GREEN)):
        se = np.sqrt(2 / n * (1 / mu + phi))
        power = st.norm.cdf(lam / se - st.norm.ppf(1 - alpha / 2))
        ax.plot(mu, power, color=c, lw=2, label=f"n = {n} per group")
        ax.axhline(st.norm.cdf(lam / np.sqrt(2 / n * phi) - 1.96), color=c, ls=":", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("mean count per sample $\\mu$ (sequencing depth)")
    ax.set_ylabel("power (1.5-fold change, $\\phi$ = 0.1)")
    ax.set_title("(9.8)-(9.9): depth raises power only up to a ceiling set by $n$")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
    note(ax, "dotted: the ceiling\nat infinite depth", (700, 0.527), (60, 0.64))
    return fig


@figure("topics", "t10_correlation_traps")
def fig_t10_correlation_traps():
    # Anscombe's quartet (Anscombe 1973): identical r, different pictures
    x = np.array([10, 8, 13, 9, 11, 14, 6, 4, 12, 7, 5])
    ys = [np.array([8.04, 6.95, 7.58, 8.81, 8.33, 9.96, 7.24, 4.26, 10.84, 4.82, 5.68]),
          np.array([9.14, 8.14, 8.74, 8.77, 9.26, 8.10, 6.13, 3.10, 9.13, 7.26, 4.74]),
          np.array([7.46, 6.77, 12.74, 7.11, 7.81, 8.84, 6.08, 5.39, 8.15, 6.42, 5.73])]
    x4 = np.array([8, 8, 8, 8, 8, 8, 8, 19, 8, 8, 8])
    y4 = np.array([6.58, 5.76, 7.71, 8.84, 8.47, 7.04, 5.25, 12.50, 5.56, 7.91, 6.89])
    fig, ax = plt.subplots(1, 5, figsize=(14, 3.0))
    for a, (xx, yy) in zip(ax[:4], [(x, ys[0]), (x, ys[1]), (x, ys[2]), (x4, y4)]):
        a.scatter(xx, yy, s=16, color=BLUE)
        b = np.polyfit(xx, yy, 1); g = np.array([3, 20])
        a.plot(g, np.polyval(b, g), color=RED, lw=1.5)
        a.set_title(f"r = {np.corrcoef(xx, yy)[0, 1]:.2f}")
        a.set_xticks([]); a.set_yticks([])
    ax[0].set_ylabel("Anscombe: same r, same line")
    rng = np.random.default_rng(10)
    truth = rng.lognormal(3, 0.5, 60)
    a1 = truth * rng.lognormal(0, 0.05, 60); a2 = 2 * truth * rng.lognormal(0, 0.05, 60)
    mean_, diff = (np.log2(a1) + np.log2(a2)) / 2, np.log2(a2) - np.log2(a1)
    ax[4].scatter(mean_, diff, s=12, color=PURPLE)
    md, sd = diff.mean(), diff.std(ddof=1)
    for v, ls in ((md, "-"), (md - 1.96 * sd, "--"), (md + 1.96 * sd, "--")):
        ax[4].axhline(v, color=GREY, ls=ls)
    ax[4].axhline(0, color="black", lw=0.8)
    ax[4].set_title(f"Bland-Altman: r = {np.corrcoef(a1, a2)[0, 1]:.2f},\nyet assay 2 reads 2x (diff = 1)")
    ax[4].set_xlabel("mean of log2 readings"); ax[4].set_ylabel("log2 difference")
    return fig


@figure("topics", "t11_ci_pi_influence")
def fig_t11_ci_pi_influence():
    rng = np.random.default_rng(11)
    n = 25
    x = rng.uniform(0, 10, n); y = 2 + 0.8 * x + rng.normal(0, 1.5, n)
    X = np.column_stack([np.ones(n), x])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta; s = np.sqrt(resid @ resid / (n - 2))
    XtXi = np.linalg.inv(X.T @ X)
    g = np.linspace(-1, 11, 100); G0 = np.column_stack([np.ones(100), g])
    h = np.einsum("ij,jk,ik->i", G0, XtXi, G0); t = st.t.ppf(0.975, n - 2)
    fit = G0 @ beta
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    ax[0].fill_between(g, fit - t * s * np.sqrt(1 + h), fit + t * s * np.sqrt(1 + h),
                       color=ORANGE, alpha=0.2, label="95% prediction interval (11.9)")
    ax[0].fill_between(g, fit - t * s * np.sqrt(h), fit + t * s * np.sqrt(h),
                       color=BLUE, alpha=0.35, label="95% CI for the mean (11.8)")
    ax[0].plot(g, fit, color=BLUE, lw=2); ax[0].scatter(x, y, s=14, color="black")
    ax[0].set_title("Where is the mean line vs where will a new point land?")
    ax[0].set_xlabel("x"); ax[0].set_ylabel("y"); ax[0].legend(fontsize=8, loc="upper left")
    x2 = np.r_[x, 25]; y2 = np.r_[y, 5]
    X2 = np.column_stack([np.ones(n + 1), x2]); b2 = np.linalg.lstsq(X2, y2, rcond=None)[0]
    H = X2 @ np.linalg.inv(X2.T @ X2) @ X2.T; hii = np.diag(H)
    e = y2 - X2 @ b2; s2 = np.sqrt(e @ e / (n + 1 - 2))
    r = e / (s2 * np.sqrt(1 - hii)); D = r ** 2 / 2 * hii / (1 - hii)
    sc = ax[1].scatter(x2, y2, c=D, cmap="viridis", s=20 + 300 * D / D.max())
    gg = np.array([0, 26])
    ax[1].plot(gg, beta[0] + beta[1] * gg, color=GREY, ls="--", label="fit without the point")
    ax[1].plot(gg, b2[0] + b2[1] * gg, color=RED, lw=2, label="fit with it")
    plt.colorbar(sc, ax=ax[1], label="Cook's distance (11.11)")
    note(ax[1], f"leverage h = {hii[-1]:.2f}\nCook's D = {D[-1]:.1f}", (25, 5), (14, 1), RED)
    ax[1].set_title("One high-leverage point drags the line")
    ax[1].set_xlabel("x"); ax[1].legend(fontsize=8, loc="upper left")
    return fig


@figure("topics", "t04_gamma_poisson")
def fig_t04_gamma_poisson():
    rng = np.random.default_rng(4)
    mu, phi, N = 10, 0.5, 20000
    lam = rng.gamma(1 / phi, mu * phi, N)          # each sample's true rate
    y = rng.poisson(lam)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].hist(lam, bins=70, color=PURPLE, alpha=0.7, density=True)
    ax[0].axvline(mu, color="black", lw=1.5)
    ax[0].set_title(f"Step 1: each mouse has its own rate $\\Lambda$\n"
                    f"mean {lam.mean():.1f}, variance {lam.var():.0f} ($\\phi\\mu^2$ = {phi * mu ** 2:.0f})")
    ax[0].set_xlabel("true expression rate $\\Lambda$ of one mouse"); ax[0].set_yticks([])
    k = np.arange(0, 45)
    ax[1].bar(k, np.bincount(y, minlength=100)[:45] / N, color=RED, alpha=0.7,
              label=f"counts: variance {y.var():.0f} = {mu} + {phi * mu ** 2:.0f}")
    ax[1].plot(k, st.poisson.pmf(k, mu), "o-", color=GREY, ms=3,
               label=f"Poisson({mu}): variance {mu}")
    ax[1].set_title("Step 2: count reads from that rate (Poisson)\n= negative binomial, (4.8)-(4.9)")
    ax[1].set_xlabel("read count"); ax[1].set_ylabel("probability")
    ax[1].legend(fontsize=8)
    return fig


@figure("topics", "t12_contrasts")
def fig_t12_contrasts():
    rng = np.random.default_rng(12)
    doses = ["control", "low", "mid", "high"]
    true = np.array([10, 10.6, 11.2, 11.8]); n = 6
    y = true[:, None] + rng.normal(0, 1.0, (4, n))
    m = y.mean(1); s2 = y.var(1, ddof=1).mean(); se = np.sqrt(s2 / n)
    t = st.t.ppf(0.975, 4 * (n - 1))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].errorbar(range(4), m, yerr=t * se, fmt="o", color=BLUE, capsize=4, lw=2)
    for i in range(4):
        ax[0].scatter(np.full(n, i) + rng.uniform(-.12, .12, n), y[i], s=10, color=GREY)
    ax[0].set_xticks(range(4), doses); ax[0].set_ylabel("response")
    ax[0].set_title("Four doses, 6 mice each: means with 95% CIs")
    cs = {"high vs control\n(-1, 0, 0, 1)": np.array([-1, 0, 0, 1]),
          "treated vs control\n(-1, 1/3, 1/3, 1/3)": np.array([-1, 1 / 3, 1 / 3, 1 / 3]),
          "linear trend\n(-3, -1, 1, 3)/10": np.array([-3, -1, 1, 3]) / 10}
    for i, (lab, c) in enumerate(cs.items()):
        L = c @ m; seL = np.sqrt(s2 * np.sum(c ** 2) / n)
        pv = 2 * st.t.sf(abs(L / seL), 4 * (n - 1))
        ax[1].errorbar(L, i, xerr=t * seL, fmt="o", color=RED, capsize=4, lw=2)
        ax[1].text(L, i + 0.22, f"L = {L:.2f}, p = {pv:.3f}", ha="center", fontsize=8.5)
    ax[1].axvline(0, color="black", lw=0.8)
    ax[1].set_yticks(range(3), list(cs)); ax[1].set_ylim(-0.5, 2.7)
    ax[1].set_xlabel("contrast estimate $\\hat L = \\sum c_j \\bar y_j$ with 95% CI, (12.3)")
    ax[1].set_title("One question = one set of weights")
    return fig


@figure("topics", "t13_glm")
def fig_t13_glm():
    mu = np.linspace(0.01, 10, 300)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].plot(mu, np.ones_like(mu) * 2, color=GREY, lw=2, label="normal: V = constant")
    ax[0].plot(mu, mu, color=BLUE, lw=2, label="Poisson: V($\\mu$) = $\\mu$")
    ax[0].plot(mu, mu + 0.2 * mu ** 2, color=RED, lw=2, label="NB: $\\mu + \\phi\\mu^2$ ($\\phi$ = 0.2)")
    ax[0].plot(mu, mu ** 2 / 5, color=ORANGE, lw=2, label="gamma: $\\propto \\mu^2$")
    ax[0].set_xlabel("mean $\\mu$"); ax[0].set_ylabel("variance")
    ax[0].set_ylim(0, 30); ax[0].legend(fontsize=8)
    ax[0].set_title("The family = how variance grows with the mean, (13.2)")
    rng = np.random.default_rng(13)
    x = rng.uniform(-3, 3, 150)
    p = 1 / (1 + np.exp(-(-0.5 + 1.2 * x)))
    y = rng.binomial(1, p)
    g = np.linspace(-3, 3, 200)
    ax[1].scatter(x, y + rng.uniform(-0.03, 0.03, 150), s=10, color=GREY, alpha=0.7,
                  label="each dot: one sample (0 or 1)")
    ax[1].plot(g, 1 / (1 + np.exp(-(-0.5 + 1.2 * g))), color=BLUE, lw=2,
               label="$\\pi(x) = 1/(1+e^{-(\\beta_0+\\beta_1 x)})$")
    ax[1].set_xlabel("marker level x"); ax[1].set_ylabel("probability of response")
    ax[1].set_title("Logistic regression, (13.6): the curve never leaves [0, 1]")
    ax[1].legend(fontsize=8, loc="center left", bbox_to_anchor=(0.0, 0.62))
    note(ax[1], f"+1 in x multiplies the odds\nby $e^{{1.2}}$ = {np.exp(1.2):.1f}", (0.4, 0.5), (1.0, 0.2))
    return fig


@figure("topics", "t14_partial_pooling")
def fig_t14_partial_pooling():
    rng = np.random.default_rng(14)
    J = 25; sb, se_ = 1.0, 3.0
    nj = rng.integers(2, 60, J)
    b = rng.normal(0, sb, J)
    raw = np.array([rng.normal(bb, se_, k).mean() for bb, k in zip(b, nj)])
    lam = sb ** 2 / (sb ** 2 + se_ ** 2 / nj)
    blup = lam * raw
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    for k, r, bl in zip(nj, raw, blup):
        ax.annotate("", xy=(k, bl), xytext=(k, r), arrowprops=dict(arrowstyle="->", color=GREY))
    ax.scatter(nj, raw, color=RED, s=25, label="raw cluster mean $\\bar y_j$", zorder=3)
    ax.scatter(nj, blup, color=BLUE, s=25, label="partially pooled $\\hat b_j$, (14.6)", zorder=3)
    ax.axhline(0, color="black", lw=1)
    ax.set_xlabel("observations in the cluster $n_j$"); ax.set_ylabel("cluster deviation")
    ax.set_title("Small clusters are pulled hard toward the overall mean; big ones keep their value")
    ax.legend(fontsize=8)
    return fig


@figure("topics", "t15_missingness")
def fig_t15_missingness():
    rng = np.random.default_rng(15)
    n = 4000
    age = rng.normal(50, 10, n)
    y = 0.08 * age + rng.normal(0, 1, n) + 20
    mechs = {
        "MCAR: missing at random coin flips": rng.uniform(size=n) < 0.4,
        "MAR: older people skip visits\n(depends on age, which we see)": rng.uniform(size=n) < 1 / (1 + np.exp(-(age - 55) / 4)),
        "MNAR: low values fall below\nthe detection limit": y < np.quantile(y, 0.4),
    }
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.5), sharey=True)
    bins = np.linspace(y.min(), y.max(), 40)
    for a, (title, miss) in zip(ax, mechs.items()):
        a.hist(y, bins=bins, color=GREY, alpha=0.4, label=f"all values: mean {y.mean():.2f}")
        a.hist(y[~miss], bins=bins, color=BLUE, alpha=0.7, label=f"observed: mean {y[~miss].mean():.2f}")
        a.set_title(title); a.set_xlabel("measurement")
        a.legend(fontsize=7.5, loc="upper right")
        a.set_ylim(0, a.get_ylim()[1] * 1.3)
    ax[0].set_ylabel("people")
    return fig


@figure("topics", "t16_svd")
def fig_t16_svd():
    rng = np.random.default_rng(16)
    n, p, r = 60, 40, 3
    U = rng.normal(size=(n, r)); V = rng.normal(size=(p, r))
    X = U @ np.diag([6, 4, 2.5]) @ V.T / np.sqrt(p) * 3 + rng.normal(0, 1, (n, p))
    d = np.linalg.svd(X, compute_uv=False)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.5))
    y = np.array([2.0, 3.0]); x = np.array([3.0, 1.0])
    proj = (x @ y) / (x @ x) * x
    for v, c, lab in ((x * 1.4, GREY, "direction x"), (y, BLUE, "y"), (proj, RED, "proj$_x$(y)")):
        ax[0].annotate("", xy=v, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=c, lw=2))
        ax[0].text(*(v * 1.04 + [0.05, 0.05]), lab, color=c)
    ax[0].plot([proj[0], y[0]], [proj[1], y[1]], color=ORANGE, ls="--", lw=2)
    ax[0].text(2.75, 2.05, "residual,\nat 90°", color=ORANGE, fontsize=8.5)
    ax[0].set_xlim(-0.3, 4.6); ax[0].set_ylim(-0.3, 3.4); ax[0].set_aspect("equal")
    ax[0].set_title("Projection, (16.2): the closest point")
    ax[1].bar(np.arange(1, 21), d[:20], color=[RED] * 3 + [GREY] * 17)
    ax[1].set_xlabel("component j"); ax[1].set_ylabel("singular value $d_j$")
    ax[1].set_title("60 x 40 matrix = 3 patterns + noise")
    err = [np.sum(d[k:] ** 2) for k in range(0, 21)]
    ax[2].plot(range(0, 21), err, "o-", color=BLUE)
    ax[2].set_xlabel("k components kept"); ax[2].set_ylabel("$\\|X - X_k\\|_F^2 = \\sum_{j>k} d_j^2$")
    ax[2].set_title("Eckart-Young, (16.8): error left after k")
    ax[2].axvline(3, color=RED, ls=":")
    return fig


@figure("topics", "t17_parallel_analysis")
def fig_t17_parallel_analysis():
    rng = np.random.default_rng(17)
    n, p = 40, 200
    grp = np.repeat([0, 1], n // 2)
    X = rng.normal(0, 1, (n, p))
    X[:, :30] += grp[:, None] * 1.2
    X[:, 30:50] += rng.normal(0, 1, n)[:, None] * 0.9
    Xc = X - X.mean(0)
    d = np.linalg.svd(Xc, compute_uv=False); pve = d ** 2 / np.sum(d ** 2)
    perm = []
    for _ in range(50):
        Xp = np.column_stack([rng.permutation(X[:, j]) for j in range(p)])
        Xp -= Xp.mean(0)
        dp = np.linalg.svd(Xp, compute_uv=False); perm.append(dp ** 2 / np.sum(dp ** 2))
    perm = np.percentile(np.array(perm), 95, axis=0)
    k = np.arange(1, 16)
    fig, ax = plt.subplots(figsize=(8, 3.6))
    ax.plot(k, 100 * pve[:15], "o-", color=BLUE, lw=2, label="real data")
    ax.plot(k, 100 * perm[:15], "s--", color=GREY, lw=2,
            label="95th percentile after shuffling each gene\n(no structure left)")
    ax.fill_between(k, 0, 100 * perm[:15], color=GREY, alpha=0.15)
    ax.set_xlabel("principal component"); ax.set_ylabel("% of variance explained, (17.3)")
    ax.set_title("Parallel analysis: keep the PCs that beat shuffled data (here 2)")
    ax.legend(fontsize=8)
    return fig


@figure("topics", "t18_distance_concentration")
def fig_t18_distance_concentration():
    rng = np.random.default_rng(18)
    dims = [2, 5, 10, 30, 100, 300, 1000, 3000]
    ratio = []
    for p in dims:
        X = rng.normal(size=(500, p)); q = rng.normal(size=p)
        dd = np.sqrt(((X - q) ** 2).sum(1))
        ratio.append((dd.max() - dd.min()) / dd.min())
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    ax[0].plot(dims, ratio, "o-", color=BLUE, lw=2)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("number of features p"); ax[0].set_ylabel("(farthest - nearest) / nearest")
    ax[0].set_title("(18.7): in high dimensions everything is equally far")
    for p, c in ((2, GREEN), (1000, RED)):
        X = rng.normal(size=(2000, p)); q = rng.normal(size=p)
        dd = np.sqrt(((X - q) ** 2).sum(1))
        ax[1].hist(dd / dd.mean(), bins=50, color=c, alpha=0.6, density=True, label=f"p = {p}")
    ax[1].set_xlabel("distance to a query point / average distance")
    ax[1].set_title("Distances from one point to 2,000 others")
    ax[1].legend(); ax[1].set_yticks([])
    return fig


@figure("topics", "t19_confounded_design")
def fig_t19_confounded_design():
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.4), gridspec_kw=dict(width_ratios=[1, 1, 1.4]))
    layouts = {"balanced": [[3, 3], [3, 3]], "fully confounded": [[6, 0], [0, 6]]}
    for a, (name, tab) in zip(ax[:2], layouts.items()):
        tab = np.array(tab)
        a.imshow(tab, cmap="Blues", vmin=0, vmax=8)
        for i in range(2):
            for j in range(2):
                a.text(j, i, f"{tab[i, j]} samples", ha="center", va="center", fontsize=10)
        a.set_xticks([0, 1], ["batch 1", "batch 2"]); a.set_yticks([0, 1], ["control", "treated"])
        a.set_title(name); a.grid(False)
    r2 = np.linspace(0, 0.97, 200)
    ax[2].plot(r2, np.sqrt(1 / (1 - r2)), color=RED, lw=2)
    ax[2].set_xlabel("$R^2$ of condition on batch (how confounded)")
    ax[2].set_ylabel("SE of condition effect\n/ SE if balanced")
    ax[2].set_title("SE inflation $\\sqrt{\\mathrm{VIF}} = 1/\\sqrt{1 - R^2}$, (11.12)")
    note(ax[2], "R² = 0.8: SE x 2.24", (0.8, np.sqrt(5)), (0.25, 4.0), RED)
    note(ax[2], "as R² -> 1 the effect is\nnot identifiable at all", (0.97, np.sqrt(1 / 0.03)), (0.35, 5.3), RED)
    return fig


@figure("topics", "t20_dispersion_ma")
def fig_t20_dispersion_ma():
    rng = np.random.default_rng(20)
    G, n = 3000, 3
    mu = np.exp(rng.uniform(np.log(2), np.log(5000), G))
    trend = 0.05 + 1.0 / mu
    phi = trend * rng.lognormal(0, 0.5, G)
    y = rng.poisson(rng.gamma(1 / phi[:, None], mu[:, None] * phi[:, None], (G, n)))
    m = y.mean(1); v = y.var(1, ddof=1)
    keep = m > 0                                   # a gene with all zeros has no estimate
    m, v = m[keep], v[keep]
    raw = (v - m) / m ** 2                         # moment estimate; can be negative
    ok = raw > 1e-3                                # plot only estimates the log axis can show
    tr = 0.05 + 1.0 / m
    d0 = 6  # prior weight, in degrees of freedom, of the trend
    shr = np.clip((d0 * tr + (n - 1) * raw) / (d0 + n - 1), 1e-3, None)
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.8))
    ax[0].scatter(m[ok], raw[ok], s=3, color=GREY, alpha=0.4, label="gene-wise estimate (n = 3)")
    ax[0].scatter(m, shr, s=3, color=BLUE, alpha=0.4, label="shrunk toward the trend")
    gg = np.logspace(np.log10(m[ok].min()), np.log10(m.max()), 100)
    ax[0].plot(gg, 0.05 + 1 / gg, color=RED, lw=2, label="fitted trend")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 20)
    ax[0].set_xlabel("mean count"); ax[0].set_ylabel("dispersion $\\phi$")
    ax[0].set_title("Empirical Bayes dispersion: borrow from 3,000 genes")
    ax[0].legend(fontsize=8, loc="lower left", markerscale=3)
    # MA plot: no true change for 90% of genes
    lfc_true = np.where(rng.uniform(size=G) < 0.1, rng.normal(0, 1.2, G), 0)
    se = np.sqrt(2 / n * (1 / mu + phi)) / np.log(2)
    est = lfc_true + rng.normal(0, se)
    tau2 = np.var(lfc_true)
    shrunk = est * tau2 / (tau2 + se ** 2)
    ax[1].scatter(mu, est, s=3, color=GREY, alpha=0.4, label="raw log2 fold change")
    ax[1].scatter(mu, shrunk, s=3, color=BLUE, alpha=0.5, label="shrunken (lfcShrink-like)")
    ax[1].axhline(0, color="black", lw=0.8)
    ax[1].set_xscale("log"); ax[1].set_ylim(-6, 6)
    ax[1].set_xlabel("mean count (A)"); ax[1].set_ylabel("log2 fold change (M)")
    ax[1].set_title("MA plot: low counts give wild fold changes")
    ax[1].legend(fontsize=8, markerscale=3)
    return fig


@figure("topics", "t21_pseudobulk")
def fig_t21_pseudobulk():
    rng = np.random.default_rng(21)
    reps, D, m = 1000, 4, 200
    p_cell, p_pb = [], []
    for _ in range(reps):
        b = rng.normal(0, 0.5, 2 * D)                   # donor effects, NO condition effect
        cells = b[:, None] + rng.normal(0, 1, (2 * D, m))
        a, c = cells[:D].ravel(), cells[D:].ravel()
        p_cell.append(st.ttest_ind(a, c).pvalue)
        p_pb.append(st.ttest_ind(cells[:D].mean(1), cells[D:].mean(1)).pvalue)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5), sharey=True)
    for a, p, c, title in ((ax[0], p_cell, RED, "per-cell t-test (1,600 'replicates')"),
                           (ax[1], p_pb, GREEN, "pseudobulk t-test (4 vs 4 donors)")):
        p = np.array(p)
        a.hist(p, bins=20, range=(0, 1), color=c, alpha=0.75)
        a.axhline(reps / 20, color="black", ls="--", lw=1)
        a.set_title(f"{title}\n{(p < 0.05).mean():.0%} false positives at p < 0.05")
        a.set_xlabel("p-value (no real difference)")
    ax[0].set_ylabel(f"of {reps} simulated experiments")
    return fig


@figure("topics", "t22_rare_populations")
def fig_t22_rare_populations():
    y = np.logspace(0, 4, 200)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    ax[0].plot(y, 100 / np.sqrt(y), color=BLUE, lw=2)
    ax[0].set_xscale("log")
    for k in (10, 100, 1000):
        ax[0].scatter([k], [100 / np.sqrt(k)], color=RED, zorder=3)
        ax[0].text(k * 1.15, 100 / np.sqrt(k) + 2, f"{k} cells: {100 / np.sqrt(k):.0f}%", fontsize=8.5)
    ax[0].set_xlabel("cells counted in the population $Y_{ci}$")
    ax[0].set_ylabel("relative SE (%)")
    ax[0].set_title("(22.4): counting noise alone, RSE = $1/\\sqrt{Y}$")
    rng = np.random.default_rng(22)
    for tot, c, step in ((20000, RED, 1), (500000, GREEN, 5)):
        counts = rng.poisson(0.001 * tot, 5000)
        edges = (np.arange(counts.min(), counts.max() + step + 1, step) - 0.5) / tot * 100
        ax[1].hist(100 * counts / tot, bins=edges, color=c, alpha=0.6, density=True,
                   label=f"{tot:,} events per sample")
    ax[1].axvline(0.1, color="black", ls="--")
    ax[1].set_xlabel("measured frequency (%) of a 0.1% population")
    ax[1].set_title("Same true frequency, identical samples")
    ax[1].legend(fontsize=8); ax[1].set_yticks([])
    return fig


@figure("topics", "t23_beta_m")
def fig_t23_beta_m():
    rng = np.random.default_rng(23)
    G, n = 3000, 8
    mM = rng.uniform(-6, 6, G)
    M = mM[:, None] + rng.normal(0, 0.6, (G, n))
    B = 2 ** M / (1 + 2 ** M)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    ax[0].scatter(B.mean(1), B.std(1, ddof=1), s=4, color=RED, alpha=0.4)
    ax[0].set_xlabel("mean beta value of a CpG"); ax[0].set_ylabel("SD across 8 samples")
    ax[0].set_title("Beta scale: spread squeezed near 0 and 1")
    ax[1].scatter(M.mean(1), M.std(1, ddof=1), s=4, color=BLUE, alpha=0.4)
    ax[1].set_xlabel("mean M-value of the same CpG"); ax[1].set_ylabel("SD across 8 samples")
    ax[1].set_ylim(0, ax[0].get_ylim()[1] * 0 + 1.2)
    ax[1].set_title("M scale: the same spread everywhere")
    return fig


@figure("topics", "t24_manhattan_qq")
def fig_t24_manhattan_qq():
    rng = np.random.default_rng(24)
    chrom_len = np.array([250, 240, 200, 190, 180, 170, 160, 145, 140, 135, 135, 133,
                          115, 107, 102, 90, 83, 80, 59, 64, 47, 51]) * 20
    pos, chrom, logp = [], [], []
    start = 0
    peaks = {3: 0.4, 9: 0.6, 16: 0.3}
    for c, L in enumerate(chrom_len, 1):
        x = np.arange(L)
        z = rng.normal(0, 1, L) * 1.03             # slight inflation
        if c in peaks:
            ctr = int(peaks[c] * L)
            z += 7 * np.exp(-((x - ctr) / 15.0) ** 2)
        p = 2 * st.norm.sf(np.abs(z))
        pos.append(start + x); chrom.append(np.full(L, c)); logp.append(-np.log10(p))
        start += L
    pos, chrom, logp = map(np.concatenate, (pos, chrom, logp))
    fig, ax = plt.subplots(1, 2, figsize=(13, 3.6), gridspec_kw=dict(width_ratios=[2.6, 1]))
    ax[0].scatter(pos, logp, c=np.where(chrom % 2, BLUE, GREY), s=3)
    ax[0].axhline(-np.log10(5e-8), color=RED, ls="--")
    ax[0].text(pos.max() * 0.01, -np.log10(5e-8) + 0.4, "genome-wide threshold p = 5e-8, (24.5)",
               color=RED, fontsize=8.5)
    ax[0].set_xticks([])
    ax[0].set_xlabel("chromosome 1 ... 22 (position)"); ax[0].set_ylabel("$-\\log_{10} p$")
    ax[0].set_title("Manhattan plot: each dot is one SNP")
    pn = np.sort(10 ** -logp)
    exp = -np.log10((np.arange(1, pn.size + 1) - 0.5) / pn.size)
    ax[1].scatter(exp, -np.log10(pn), s=3, color=BLUE)
    mx = exp.max(); ax[1].plot([0, mx], [0, mx], color=RED)
    chi = st.chi2.isf(10 ** -logp, 1)
    lam = np.median(chi) / 0.4549
    ax[1].set_title(f"Q-Q plot: $\\lambda_{{GC}}$ = {lam:.2f}, (24.4)")
    ax[1].set_xlabel("expected $-\\log_{10} p$"); ax[1].set_ylabel("observed")
    return fig


@figure("topics", "t25_missing_intensity")
def fig_t25_missing_intensity():
    rng = np.random.default_rng(25)
    P, n = 2000, 12
    mu = rng.normal(24, 2.5, P)
    y = mu[:, None] + rng.normal(0, 0.8, (P, n))
    lod = rng.normal(21.5, 0.6, (P, n))                 # detection limit varies a little
    miss = y < lod
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    obs_mean = np.array([row[~m].mean() if (~m).any() else np.nan for row, m in zip(y, miss)])
    ax[0].scatter(obs_mean, miss.mean(1), s=5, color=BLUE, alpha=0.4)
    ax[0].set_xlabel("mean of the OBSERVED log2 intensities"); ax[0].set_ylabel("fraction missing")
    ax[0].set_title("Low-abundance proteins go missing: left-censoring")
    allv, obsv = y.ravel(), y[~miss]
    bins = np.linspace(14, 34, 60)
    ax[1].hist(allv, bins=bins, color=GREY, alpha=0.4, label="all true values")
    ax[1].hist(obsv, bins=bins, color=BLUE, alpha=0.7, label="what the instrument reports")
    ax[1].axvline(21.5, color=RED, ls="--")
    ax[1].text(21.3, ax[1].get_ylim()[1] * 0.85, "typical detection\nlimit", color=RED,
               fontsize=8.5, ha="right")
    ax[1].set_xlabel("log2 intensity"); ax[1].legend(fontsize=8, loc="upper right")
    ax[1].set_title("The missing values are the LOW ones (MNAR)")
    return fig


@figure("topics", "t26_closure")
def fig_t26_closure():
    rng = np.random.default_rng(26)
    n = 300
    A = rng.lognormal(3, 0.5, n); B = rng.lognormal(3, 0.5, n); C = rng.lognormal(4, 0.8, n)
    tot = A + B + C
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
    ax[0].scatter(A, B, s=10, color=GREY)
    ax[0].set_title(f"Absolute abundance: taxa A and B independent\nr = {np.corrcoef(A, B)[0, 1]:.2f}")
    ax[0].set_xlabel("taxon A (cells)"); ax[0].set_ylabel("taxon B (cells)")
    ax[1].scatter(A / tot, B / tot, s=10, color=RED)
    ax[1].set_title(f"Same samples as shares: a spurious\nr = {np.corrcoef(A / tot, B / tot)[0, 1]:.2f} appears")
    ax[1].set_xlabel("share of A"); ax[1].set_ylabel("share of B")
    note(ax[1], "samples where taxon C bloomed:\nBOTH shares shrink together", (0.05, 0.06), (0.35, 0.65), RED)
    return fig


def _morans_i(Z):
    """Moran's I on a grid with rook (up/down/left/right) neighbours, eq. (27.1)."""
    x = Z - Z.mean()
    num = 2 * ((x[:, 1:] * x[:, :-1]).sum() + (x[1:, :] * x[:-1, :]).sum())
    W = 2 * (x[:, 1:].size + x[1:, :].size)
    return Z.size / W * num / (x ** 2).sum()


@figure("topics", "t27_morans_i")
def fig_t27_morans_i():
    rng = np.random.default_rng(27)
    k = 30
    rand = rng.normal(size=(k, k))
    yy, xx = np.mgrid[0:k, 0:k]
    smooth = np.sin(xx / 5.0) + np.cos(yy / 6.0) + rng.normal(0, 0.3, (k, k))
    checker = ((xx + yy) % 2) * 2 - 1 + rng.normal(0, 0.3, (k, k))
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.7))
    for a, Z, lab in zip(ax, (rand, smooth, checker),
                         ("random", "patchy (spatially variable gene)", "alternating")):
        a.imshow(Z, cmap="viridis"); a.set_xticks([]); a.set_yticks([]); a.grid(False)
        a.set_title(f"{lab}\nMoran's I = {_morans_i(Z):.2f}")
    fig.suptitle("Expression of one gene on a 30 x 30 grid of spots; "
                 f"under no pattern E[I] = -1/(n-1) = {-1 / (k * k - 1):.4f}", y=1.02)
    return fig


@figure("topics", "t28_rmst_competing")
def fig_t28_rmst_competing():
    t = np.linspace(0, 10, 400)
    S1, S2 = np.exp(-0.10 * t), np.exp(-0.18 * t)
    tau = 5
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.7))
    ax[0].plot(t, S1, color=BLUE, lw=2, label="treatment")
    ax[0].plot(t, S2, color=RED, lw=2, label="control")
    m = t <= tau
    ax[0].fill_between(t[m], S2[m], S1[m], color=ORANGE, alpha=0.35)
    r1 = (1 - np.exp(-0.10 * tau)) / 0.10; r2 = (1 - np.exp(-0.18 * tau)) / 0.18
    ax[0].axvline(tau, color=GREY, ls=":")
    note(ax[0], f"RMST difference up to $\\tau$ = 5:\n{r1:.2f} - {r2:.2f} = {r1 - r2:.2f} years",
         (3.5, 0.62), (5.6, 0.85), ORANGE)
    ax[0].set_xlabel("years"); ax[0].set_ylabel("survival S(t)")
    ax[0].set_title("(28.12): the area between curves is time gained")
    ax[0].legend(loc="lower left")
    h1, h2 = 0.05, 0.15                    # cause-specific hazards: relapse, death
    cif1 = h1 / (h1 + h2) * (1 - np.exp(-(h1 + h2) * t))
    naive = 1 - np.exp(-h1 * t)
    ax[1].plot(t, naive, color=RED, lw=2, ls="--", label="1 - KM, deaths treated as censored")
    ax[1].plot(t, cif1, color=BLUE, lw=2, label="cumulative incidence, (28.13)")
    ax[1].set_xlabel("years"); ax[1].set_ylabel("probability of relapse by t")
    ax[1].set_title("Competing death: 1 - KM overstates relapse risk")
    ax[1].legend(fontsize=8.5)
    return fig


@figure("topics", "t29_gsea")
def fig_t29_gsea():
    rng = np.random.default_rng(29)
    N, NS = 2000, 60
    stat = np.sort(rng.normal(0, 1, N))[::-1]
    # set members concentrated near the top of the ranking
    members = np.unique(np.r_[rng.choice(250, 40, replace=False), rng.choice(N, 20, replace=False)])
    inset = np.zeros(N, bool); inset[members] = True
    w = np.abs(stat) * inset
    step = np.where(inset, w / w.sum(), -1.0 / (N - inset.sum()))
    rs = np.cumsum(step)
    es_i = np.argmax(np.abs(rs))
    fig, ax = plt.subplots(3, 1, figsize=(9, 4.6), sharex=True,
                           gridspec_kw=dict(height_ratios=[3, 0.6, 1.2]))
    ax[0].plot(rs, color=GREEN, lw=2)
    ax[0].axhline(0, color="black", lw=0.8)
    ax[0].scatter([es_i], [rs[es_i]], color=RED, zorder=3)
    note(ax[0], f"ES = {rs[es_i]:.2f}: the largest excursion from 0", (es_i, rs[es_i]), (700, rs[es_i] * 0.9), RED)
    ax[0].set_ylabel("running sum")
    ax[0].set_title("GSEA, (29.4): walk down the ranked genes; up at set members, down otherwise")
    ax[1].vlines(np.where(inset)[0], 0, 1, color="black", lw=0.7)
    ax[1].set_yticks([]); ax[1].set_ylabel("in set", rotation=0, ha="right", va="center")
    ax[1].grid(False)
    ax[2].fill_between(np.arange(N), stat, color=GREY, alpha=0.6)
    ax[2].set_ylabel("statistic $r_j$"); ax[2].set_xlabel("gene rank (most up-regulated first)")
    return fig


@figure("topics", "t30_networks")
def fig_t30_networks():
    r = np.linspace(0, 1, 200)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    for b, c in ((1, GREY), (6, BLUE), (12, RED)):
        ax[0].plot(r, r ** b, color=c, lw=2, label=f"$\\beta$ = {b}")
    ax[0].set_xlabel("|correlation| between two genes"); ax[0].set_ylabel("connection strength $a_{ij}$")
    ax[0].set_title("(30.1): soft thresholding keeps strong links only")
    ax[0].legend()
    rng = np.random.default_rng(30)
    n = 400
    A = rng.normal(size=n); B = 0.8 * A + rng.normal(0, 0.6, n); C = 0.8 * B + rng.normal(0, 0.6, n)
    X = np.column_stack([A, B, C])
    R = np.corrcoef(X.T); Pm = np.linalg.inv(R)
    part = -Pm / np.sqrt(np.outer(np.diag(Pm), np.diag(Pm)))
    pairs = [(0, 1, "A-B"), (1, 2, "B-C"), (0, 2, "A-C")]
    xs = np.arange(3)
    ax[1].bar(xs - 0.18, [R[i, j] for i, j, _ in pairs], width=0.35, color=GREY, label="marginal correlation")
    ax[1].bar(xs + 0.18, [part[i, j] for i, j, _ in pairs], width=0.35, color=GREEN,
              label="partial correlation (given the third)")
    ax[1].set_xticks(xs, [p[2] for p in pairs]); ax[1].axhline(0, color="black", lw=0.8)
    ax[1].set_title("Chain A -> B -> C: A-C is indirect")
    ax[1].legend(fontsize=8); ax[1].set_ylim(-0.1, 1.15)
    return fig


@figure("topics", "t31_calibration_pr")
def fig_t31_calibration_pr():
    rng = np.random.default_rng(31)
    n = 4000
    lp = rng.normal(-1, 1.2, n)
    y = rng.binomial(1, 1 / (1 + np.exp(-lp)))
    p_over = 1 / (1 + np.exp(-(1.8 * (lp + 1) - 1)))      # too extreme: slope 1/1.8
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.7))
    bins = np.quantile(p_over, np.linspace(0, 1, 11))
    idx = np.clip(np.digitize(p_over, bins) - 1, 0, 9)
    pm = [p_over[idx == k].mean() for k in range(10)]; om = [y[idx == k].mean() for k in range(10)]
    ax[0].plot([0, 1], [0, 1], color=GREY, ls="--", label="perfect calibration")
    ax[0].plot(pm, om, "o-", color=RED, lw=2, label="overfitted model (slope < 1)")
    ax[0].set_xlabel("predicted probability"); ax[0].set_ylabel("observed frequency")
    ax[0].set_title("Calibration, (31.11): predictions too extreme"); ax[0].legend(fontsize=8)
    # prevalence 1%: scores with AUC about 0.9
    npos, nneg = 200, 19800
    sc = np.r_[rng.normal(1.8, 1, npos), rng.normal(0, 1, nneg)]; lab = np.r_[np.ones(npos), np.zeros(nneg)]
    lab_s = lab[np.argsort(-sc)]
    tp = np.cumsum(lab_s); fp = np.cumsum(1 - lab_s)
    tpr, fpr, prec = tp / npos, fp / nneg, tp / (tp + fp)
    auc = float(np.sum(np.diff(np.r_[0, fpr]) * tpr))
    ax[1].plot(fpr, tpr, color=BLUE, lw=2); ax[1].plot([0, 1], [0, 1], color=GREY, ls=":")
    ax[1].set_xlabel("false positive rate"); ax[1].set_ylabel("true positive rate (recall)")
    ax[1].set_title(f"ROC, (31.8): AUC = {auc:.2f} looks great")
    ax[2].plot(tpr, prec, color=RED, lw=2); ax[2].axhline(0.01, color=GREY, ls=":")
    ax[2].text(0.22, 0.03, "dotted: prevalence 1% = random guessing", color=GREY, fontsize=8)
    k = np.searchsorted(tpr, 0.5)
    note(ax[2], f"catching half the cases:\nonly {prec[k]:.0%} of alarms are real", (0.5, prec[k]),
         (0.4, 0.5), RED)
    ax[2].set_xlabel("recall (cases caught)"); ax[2].set_ylabel("precision (alarms that are real)")
    ax[2].set_title("Same scores, precision-recall: poor"); ax[2].set_ylim(0, 1)
    return fig


@figure("topics", "t32_collider")
def fig_t32_collider():
    rng = np.random.default_rng(32)
    n = 3000
    x = rng.normal(size=n); y = rng.normal(size=n)
    sel = x + y + rng.normal(0, 0.5, n) > 1.5            # e.g. sample passes a quality filter
    fig, ax = plt.subplots(figsize=(7.2, 4))
    ax.scatter(x[~sel], y[~sel], s=5, color=GREY, alpha=0.4, label=f"all samples: r = {np.corrcoef(x, y)[0, 1]:.2f}")
    ax.scatter(x[sel], y[sel], s=7, color=RED, alpha=0.7,
               label=f"only samples passing the filter: r = {np.corrcoef(x[sel], y[sel])[0, 1]:.2f}")
    b = np.polyfit(x[sel], y[sel], 1); g = np.linspace(-1, 3.5, 20)
    ax.plot(g, np.polyval(b, g), color=RED, lw=2)
    ax.set_xlabel("exposure X"); ax.set_ylabel("outcome Y")
    ax.set_title("Collider bias: selecting on S = X + Y creates a correlation")
    ax.legend(fontsize=8, loc="lower left")
    return fig


@figure("topics", "t33_prior_posterior")
def fig_t33_prior_posterior():
    g = np.linspace(-4, 6, 500)
    mu0, tau = 0.0, 1.0
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5), sharey=True)
    for a, sigma, title in ((ax[0], 2.0, "Noisy measurement ($\\sigma$ = 2)"),
                            (ax[1], 0.5, "Precise measurement ($\\sigma$ = 0.5)")):
        y = 3.0
        lam = tau ** 2 / (tau ** 2 + sigma ** 2)
        pm, pv = lam * y + (1 - lam) * mu0, lam * sigma ** 2
        a.plot(g, st.norm.pdf(g, mu0, tau), color=GREY, lw=2, label="prior N(0, 1)")
        a.plot(g, st.norm.pdf(g, y, sigma), color=ORANGE, lw=2, label=f"likelihood: y = {y}")
        a.plot(g, st.norm.pdf(g, pm, np.sqrt(pv)), color=BLUE, lw=2.5,
               label=f"posterior mean {pm:.2f} ($\\lambda$ = {lam:.2f})")
        a.set_title(title); a.set_xlabel("$\\theta$"); a.legend(fontsize=8)
    ax[0].set_yticks([])
    fig.suptitle("(33.3): the posterior sits between prior and data, weighted by precision", y=1.03)
    return fig


@figure("topics", "t34_rqr")
def fig_t34_rqr():
    rng = np.random.default_rng(34)
    n = 400
    x = rng.uniform(0, 2, n); mu = np.exp(0.5 + 0.8 * x)
    y_pois = rng.poisson(mu)
    y_nb = rng.poisson(rng.gamma(2, mu / 2))            # overdispersed, phi = 0.5
    def rqr(y, m):
        lo, hi = st.poisson.cdf(y - 1, m), st.poisson.cdf(y, m)
        return st.norm.ppf(rng.uniform(lo, hi))
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    ax[0].scatter(mu, (y_pois - mu) / np.sqrt(mu), s=6, color=GREY)
    ax[0].set_xlabel("fitted mean"); ax[0].set_ylabel("Pearson residual")
    ax[0].set_title("Raw residuals of counts form bands")
    q = st.norm.ppf((np.arange(1, n + 1) - 0.5) / n)
    for a, yy, lab, c in ((ax[1], y_pois, "Poisson data, Poisson model", BLUE),
                          (ax[2], y_nb, "overdispersed data, Poisson model", RED)):
        r = np.sort(rqr(yy, mu))
        a.scatter(q, r, s=6, color=c); a.plot([-3, 3], [-3, 3], color="black", lw=1)
        a.set_title(f"Randomised quantile residuals, (34.1)\n{lab}")
        a.set_xlabel("normal quantile"); a.set_ylabel("residual")
    note(ax[2], "tails too long:\nmodel misses variance", (2.2, r[-8]), (-2.8, 4), RED)
    return fig


@figure("topics", "t36_knockoffs")
def fig_t36_knockoffs():
    rng = np.random.default_rng(36)
    W = np.r_[rng.laplace(0, 0.4, 900), rng.normal(2.5, 0.8, 100)]
    ts = np.sort(np.abs(W))
    tau = next(t for t in ts if (1 + np.sum(W <= -t)) / max(1, np.sum(W >= t)) <= 0.1)
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    bins = np.linspace(-4, 5, 80)
    ax.hist(W[:900], bins=bins, color=GREY, alpha=0.7, label="null features: symmetric around 0")
    ax.hist(W[900:], bins=bins, color=GREEN, alpha=0.8, label="real features: large positive W")
    ax.axvline(tau, color=RED, lw=2); ax.axvline(-tau, color=RED, lw=1, ls="--")
    ax.text(tau + 0.1, ax.get_ylim()[1] * 0.8, f"select W >= $\\tau$ = {tau:.2f}\n"
            f"({np.sum(W >= tau)} features)", color=RED, fontsize=8.5)
    ax.text(-tau - 0.1, ax.get_ylim()[1] * 0.8, f"mirror: {np.sum(W <= -tau)} nulls below $-\\tau$\n"
            "estimate the false ones", color=RED, fontsize=8.5, ha="right")
    ax.set_xlabel("$W_j = Z_j - \\tilde Z_j$ (real minus knockoff importance), (36.5)")
    ax.set_title("Knockoffs, (36.6): the negative side counts the false discoveries (FDR 10%)")
    ax.legend(fontsize=8, loc="center right")
    return fig


@figure("topics", "t37_attenuation")
def fig_t37_attenuation():
    rng = np.random.default_rng(37)
    n = 400
    X = rng.normal(0, 1, n); W = X + rng.normal(0, 1, n); Y = 1.0 * X + rng.normal(0, 0.5, n)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.7))
    for v, c, lab in ((X, BLUE, "true X"), (W, RED, "measured W = X + noise")):
        b = np.polyfit(v, Y, 1)
        ax[0].scatter(v, Y, s=5, color=c, alpha=0.35)
        g = np.linspace(-3.5, 3.5, 20); ax[0].plot(g, np.polyval(b, g), color=c, lw=2,
                                                   label=f"slope on {lab}: {b[0]:.2f}")
    ax[0].set_xlabel("predictor"); ax[0].set_ylabel("Y")
    ax[0].set_title("Attenuation, (37.3): $\\lambda$ = 1/(1+1) = 0.5")
    ax[0].legend(fontsize=8)
    trait = rng.normal(100, 8, 2000)                  # each person's stable true value
    pre = trait + rng.normal(0, 6, 2000); post = trait + rng.normal(0, 6, 2000)
    top = pre > np.quantile(pre, 0.9)
    ax[1].scatter(pre, post, s=4, color=GREY, alpha=0.3)
    ax[1].scatter(pre[top], post[top], s=6, color=RED)
    ax[1].plot([60, 140], [60, 140], color="black", lw=1)
    ax[1].set_xlabel("first measurement"); ax[1].set_ylabel("second measurement (no treatment)")
    ax[1].set_title(f"Regression to the mean: the top 10% 'improve'\nby {pre[top].mean() - post[top].mean():.1f} "
                    "units with no intervention")
    return fig


@figure("topics", "t38_forest")
def fig_t38_forest():
    rng = np.random.default_rng(38)
    k = 8
    theta_i = rng.normal(0.4, 0.25, k); se = rng.uniform(0.1, 0.35, k)
    est = theta_i + rng.normal(0, se)
    w = 1 / se ** 2; fe = np.sum(w * est) / w.sum(); se_fe = np.sqrt(1 / w.sum())
    Q = np.sum(w * (est - fe) ** 2)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - np.sum(w ** 2) / w.sum()))
    ws = 1 / (se ** 2 + tau2); re = np.sum(ws * est) / ws.sum(); se_re = np.sqrt(1 / ws.sum())
    pi = st.t.ppf(0.975, k - 2) * np.sqrt(tau2 + se_re ** 2)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for i in range(k):
        ax.errorbar(est[i], k - i + 2, xerr=1.96 * se[i], fmt="s", color=BLUE,
                    ms=3 + 6 * w[i] / w.max(), capsize=3)
    for yv, m, s_, c, lab in ((1.6, fe, se_fe, GREY, "fixed effect"), (0.6, re, se_re, RED, "random effects")):
        ax.fill([m - 1.96 * s_, m, m + 1.96 * s_, m], [yv, yv + 0.3, yv, yv - 0.3], color=c)
        ax.text(1.35, yv, f"{lab}: {m:.2f} [{m - 1.96 * s_:.2f}, {m + 1.96 * s_:.2f}]", va="center", fontsize=8.5)
    ax.plot([re - pi, re + pi], [0.0, 0.0], color=RED, lw=3, alpha=0.5)
    ax.text(1.35, 0.0, f"95% prediction interval, (38.6): [{re - pi:.2f}, {re + pi:.2f}]",
            va="center", fontsize=8.5, color=RED)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(list(range(3, k + 3)), [f"study {k - i}" for i in range(k)][::-1])
    ax.set_xlim(-0.6, 3.4); ax.set_xlabel("effect size")
    ax.set_title(f"Forest plot: Q = {Q:.1f} on {k - 1} df, I² = {max(0, (Q - k + 1) / Q):.0%}, "
                 f"$\\hat\\tau^2$ = {tau2:.3f}")
    return fig


@figure("topics", "t39_conformal")
def fig_t39_conformal():
    rng = np.random.default_rng(39)
    def data(n, shift=0):
        x = rng.uniform(0, 10, n); y = np.sin(x) * 2 + 0.3 * x + rng.normal(0, 0.3 + 0.12 * x + shift, n)
        return x, y
    xt, yt = data(300); coef = np.polyfit(xt, yt, 5)
    xc, yc = data(200); s = np.abs(yc - np.polyval(coef, xc))
    q = np.sort(s)[int(np.ceil((200 + 1) * 0.9)) - 1]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.7))
    g = np.linspace(0, 10, 200)
    xn, yn = data(300)
    ax[0].scatter(xn, yn, s=6, color=GREY)
    ax[0].plot(g, np.polyval(coef, g), color=BLUE, lw=2)
    ax[0].fill_between(g, np.polyval(coef, g) - q, np.polyval(coef, g) + q, color=BLUE, alpha=0.2)
    cov = np.mean(np.abs(yn - np.polyval(coef, xn)) <= q)
    ax[0].set_title(f"Split conformal 90% band, (39.2): covers {cov:.0%}\nof 300 new points "
                    "(varies around 90%, right)")
    ax[0].set_xlabel("x"); ax[0].set_ylabel("y")
    covs = {"same distribution": [], "shifted (new batch)": []}
    for _ in range(300):
        xc, yc = data(100); s = np.abs(yc - np.polyval(coef, xc))
        q = np.sort(s)[int(np.ceil(101 * 0.9)) - 1]
        for lab, sh in (("same distribution", 0), ("shifted (new batch)", 0.6)):
            xn, yn = data(200, sh)
            covs[lab].append(np.mean(np.abs(yn - np.polyval(coef, xn)) <= q))
    for (lab, v), c in zip(covs.items(), (GREEN, RED)):
        ax[1].hist(v, bins=25, color=c, alpha=0.6, label=f"{lab}: mean {np.mean(v):.0%}")
    ax[1].axvline(0.9, color="black", ls="--")
    ax[1].set_xlabel("coverage on a new test set"); ax[1].set_yticks([])
    ax[1].set_title("The guarantee needs exchangeability")
    ax[1].legend(fontsize=8, loc="upper left")
    return fig


@figure("topics", "t40_mcse")
def fig_t40_mcse():
    ns = np.logspace(1, 4, 100)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    for p, c, lab in ((0.5, BLUE, "true rate 50%"), (0.05, RED, "true rate 5% (or 95%)"),
                      (0.01, GREEN, "true rate 1% (or 99%)")):
        ax[0].plot(ns, 100 * np.sqrt(p * (1 - p) / ns), color=c, lw=2, label=lab)
    ax[0].axhline(0.5, color=GREY, ls=":")
    note(ax[0], "MCSE 0.5% at a 5% rate\nneeds ~1900 runs, (40.4)", (1900, 0.5), (60, 0.2))
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("number of simulated datasets $n_{sim}$"); ax[0].set_ylabel("Monte Carlo SE (%)")
    ax[0].set_title("(40.3): MCSE = $\\sqrt{p(1-p)/n_{sim}}$"); ax[0].legend(fontsize=8)
    rng = np.random.default_rng(40)
    for n_sim, c in ((100, RED), (2000, GREEN)):
        est = rng.binomial(n_sim, 0.05, 2000) / n_sim
        ax[1].hist(100 * est, bins=np.arange(0, 13, 0.5 if n_sim == 2000 else 1), color=c, alpha=0.6,
                   density=True, label=f"$n_{{sim}}$ = {n_sim}")
    ax[1].axvline(5, color="black", ls="--")
    ax[1].set_xlabel("estimated false positive rate (%) of a test whose true rate is 5%")
    ax[1].set_title("100 runs cannot tell 4% from 6%"); ax[1].legend(); ax[1].set_yticks([])
    return fig


@figure("topics", "t41_pseudotime")
def fig_t41_pseudotime():
    rng = np.random.default_rng(41)
    n = 300
    t = np.sort(rng.uniform(0, 1, n))
    curve = lambda s: np.column_stack([np.cos(np.pi * s) * 3, np.sin(np.pi * s) * 2])
    Z = curve(t) + rng.normal(0, 0.25, (n, 2))
    g = np.linspace(0, 1, 400); Cg = curve(g)
    proj = np.array([g[np.argmin(((Cg - z) ** 2).sum(1))] for z in Z])
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.7))
    sc = ax[0].scatter(Z[:, 0], Z[:, 1], c=proj, cmap="viridis", s=12)
    ax[0].plot(Cg[:, 0], Cg[:, 1], color="black", lw=2)
    for i in range(0, n, 25):
        P = curve(proj[i:i + 1])[0]; ax[0].plot([Z[i, 0], P[0]], [Z[i, 1], P[1]], color=RED, lw=0.8)
    plt.colorbar(sc, ax=ax[0], label="pseudotime $t_i$")
    ax[0].set_xlabel("PC1"); ax[0].set_ylabel("PC2"); ax[0].set_aspect("equal")
    ax[0].set_title("(41.1): each cell projects onto the curve")
    expr = rng.poisson(np.exp(0.5 + 2.5 * np.exp(-((proj - 0.6) / 0.15) ** 2)))
    ax[1].scatter(proj, expr, s=8, color=GREY, alpha=0.6)
    B = np.column_stack([np.ones(n)] + [np.exp(-((proj - c) / 0.12) ** 2) for c in np.linspace(0, 1, 8)])
    coef = np.linalg.lstsq(B, np.log1p(expr), rcond=None)[0]
    o = np.argsort(proj)
    ax[1].plot(proj[o], np.expm1(B[o] @ coef), color=BLUE, lw=2, label="smooth fit, (41.2)")
    ax[1].set_xlabel("pseudotime (an ordering, not hours)"); ax[1].set_ylabel("counts of one gene")
    ax[1].set_title("A gene that peaks part-way along"); ax[1].legend(fontsize=8)
    return fig


@figure("topics", "t42_zero_fraction")
def fig_t42_zero_fraction():
    rng = np.random.default_rng(42)
    G, cells, phi = 1500, 500, 0.4
    mu = np.exp(rng.uniform(np.log(0.01), np.log(50), G))
    y = rng.poisson(rng.gamma(1 / phi, mu[:, None] * phi, (G, cells)))
    z = (y == 0).mean(1)
    g = np.logspace(-2, np.log10(50), 200)
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.scatter(mu, z, s=5, color=GREY, alpha=0.5, label="one gene: fraction of cells with 0 UMIs")
    ax.plot(g, np.exp(-g), color=BLUE, lw=2, label="Poisson prediction $e^{-\\mu}$")
    ax.plot(g, (1 / (1 + g * phi)) ** (1 / phi), color=RED, lw=2,
            label=f"NB prediction, (42.5), $\\phi$ = {phi}")
    ax.set_xscale("log"); ax.set_xlabel("mean UMIs per cell $\\mu$"); ax.set_ylabel("fraction of zeros")
    ax.set_title("Most zeros are expected from a small mean: no 'dropout' model needed")
    ax.legend(fontsize=8)
    return fig


@figure("topics", "t43_finemap")
def fig_t43_finemap():
    rng = np.random.default_rng(43)
    m, causal = 120, 60
    pos = np.arange(m)
    dist = np.abs(pos - causal)
    r2 = np.where(dist <= 3, rng.uniform(0.85, 0.98, m),
                  np.exp(-dist / 8.0) * rng.uniform(0.5, 1, m))
    r2[causal] = 1
    # z-scores of variants in LD share the causal variant's noise: z_j = r_j z_c + ...
    z_c = 6.0 + rng.normal()
    z = np.sqrt(r2) * z_c + np.sqrt(1 - r2) * rng.normal(0, 1, m)
    s, W = 1.0, 4.0            # SE of each estimate; prior variance of true effects, (43.1)
    abf = np.sqrt(s ** 2 / (s ** 2 + W)) * np.exp(W / (s ** 2 + W) * z ** 2 / 2)
    pip = abf / abf.sum()
    o = np.argsort(-pip); cs = o[:np.searchsorted(np.cumsum(pip[o]), 0.95) + 1]
    fig, ax = plt.subplots(2, 1, figsize=(9, 4.6), sharex=True, layout="constrained")
    sc = ax[0].scatter(pos, -np.log10(2 * st.norm.sf(np.abs(z))), c=r2, cmap="plasma", s=18)
    fig.colorbar(sc, ax=list(ax), label="$r^2$ with the causal SNP", shrink=0.6)
    ax[0].set_ylabel("$-\\log_{10} p$")
    ax[0].set_title(f"A locus: variants in LD share the signal (causal variant at {causal})")
    ax[1].bar(pos, pip, color=GREY)
    ax[1].bar(cs, pip[cs], color=RED, label=f"95% credible set: {len(cs)} variants, (43.3)")
    ax[1].set_ylabel("PIP, (43.2)"); ax[1].set_xlabel("variant position")
    ax[1].legend(fontsize=8, loc="upper left")
    return fig


@figure("topics", "t44_cells_vs_donors")
def fig_t44_cells_vs_donors():
    m = np.logspace(0, 3.5, 200)
    sd2, sc2 = 0.2, 4.0
    fig, ax = plt.subplots(figsize=(8, 3.7))
    for n, c in ((3, RED), (6, ORANGE), (12, BLUE), (24, GREEN)):
        ax.plot(m, sd2 / n + sc2 / (n * m), color=c, lw=2, label=f"n = {n} donors")
        ax.axhline(sd2 / n, color=c, ls=":", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("cells per donor m"); ax.set_ylabel("Var of the pseudobulk mean, (44.1)")
    ax.set_title("Past ~100 cells per donor, only more donors lower the variance")
    ax.legend(fontsize=8)
    return fig


@figure("topics", "t45_time_varying")
def fig_t45_time_varying():
    rng = np.random.default_rng(45)
    n = 40000
    A0 = rng.binomial(1, 0.5, n)
    L1 = 0.8 * A0 + rng.normal(0, 1, n)                    # affected by A0, drives A1 and Y
    pA1 = 1 / (1 + np.exp(-(L1 - 0.4)))
    A1 = rng.binomial(1, pA1)
    Y = 1.0 * A0 + 1.0 * A1 + 1.0 * L1 + rng.normal(0, 1, n)
    truth = 1.0 + 1.0 + 0.8
    def ols(cols, w=None):
        X = np.column_stack([np.ones(n)] + cols)
        if w is None:
            return np.linalg.lstsq(X, Y, rcond=None)[0]
        sw = np.sqrt(w); return np.linalg.lstsq(X * sw[:, None], Y * sw, rcond=None)[0]
    naive = ols([A0, A1]); adj = ols([A0, A1, L1])
    pA1_marg = A1.mean()
    sw = np.where(A1 == 1, pA1_marg / pA1, (1 - pA1_marg) / (1 - pA1))  # (45.3), A0 randomised
    msm = ols([A0, A1], sw)
    ests = {"naive: Y ~ A0 + A1": naive[1] + naive[2],
            "adjust for L1: Y ~ A0 + A1 + L1": adj[1] + adj[2],
            "IPW marginal structural model": msm[1] + msm[2]}
    fig, ax = plt.subplots(figsize=(8, 3.4))
    ax.barh(range(3), list(ests.values()), color=[GREY, ORANGE, GREEN])
    ax.axvline(truth, color=RED, lw=2)
    ax.set_ylim(-1.0, 2.6)
    ax.text(truth - 0.03, -0.75, f"truth: always vs never treated = {truth}", color=RED,
            fontsize=8.5, ha="right")
    for i, v in enumerate(ests.values()):
        ax.text(v + 0.03, i, f"{v:.2f}", va="center")
    ax.set_yticks(range(3), list(ests)); ax.set_xlim(0, 3.6)
    ax.set_xlabel("estimated effect of treatment at both times")
    ax.set_title("L1 is a confounder of A1 AND a mediator of A0: only weighting gets it right")
    return fig


@figure("topics", "t46_importance")
def fig_t46_importance():
    rng = np.random.default_rng(46)
    n = 2000
    x1 = rng.normal(size=n); x2 = x1 + rng.normal(0, 0.05, n)       # near-copy of x1
    x3 = rng.normal(size=n); x4 = rng.normal(size=n)
    y = 1.0 * x1 + 0.7 * x3 + rng.normal(0, 0.5, n)
    def fit_pi(X):
        Xc = np.column_stack([np.ones(n), X])
        lam = 5.0 * np.eye(Xc.shape[1]); lam[0, 0] = 0
        b = np.linalg.solve(Xc.T @ Xc + lam, Xc.T @ y)
        base = np.mean((y - Xc @ b) ** 2); out = []
        for j in range(1, Xc.shape[1]):
            Xp = Xc.copy(); Xp[:, j] = rng.permutation(Xp[:, j])
            out.append(np.mean((y - Xp @ b) ** 2) - base)
        return np.array(out)
    a = fit_pi(np.column_stack([x1, x3, x4])); b = fit_pi(np.column_stack([x1, x2, x3, x4]))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.4), sharex=True)
    ax[0].barh(["x1", "x3", "x4 (noise)"], a, color=[BLUE, BLUE, GREY])
    ax[0].set_title("Model with x1 only")
    ax[1].barh(["x1", "x2 (copy of x1)", "x3", "x4 (noise)"], b, color=[ORANGE, ORANGE, BLUE, GREY])
    ax[1].set_title("Add a near-copy x2: x1's credit is split")
    for a_ in ax:
        a_.set_xlabel("permutation importance: rise in MSE, (46.1)"); a_.invert_yaxis()
    return fig


@figure("topics", "t60_asv")
def fig_t60_asv():
    rng = np.random.default_rng(60)
    e, L = 0.004, 240
    reads = np.array([3000, 2000, 1000, 900, 800, 600, 300, 250, 200, 150])
    exact = reads * (1 - e) ** L
    errors = []
    for n in reads:                                     # 720 neighbours with one wrong base, the rest differ more often
        near = rng.poisson(n * (1 - e) ** (L - 1) * e / 3, 3 * L)
        errors += list(near[near > 0]) + [1] * rng.poisson(n * (1 - (1 - e) ** L - L * e * (1 - e) ** (L - 1)))
    errors = np.sort(errors)[::-1]
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.scatter(np.arange(1, 11), exact, s=45, color=BLUE, zorder=3)
    ax.scatter(np.arange(11, 11 + len(errors)), errors, s=8, color=GREY)
    ax.set(xscale="log", yscale="log", xlabel="different sequences, the most common first", ylabel="reads that are exactly like this")
    lam = reads[0] * (1 - e) ** (L - 1) * e / 3         # errors that hit one neighbour of the most common sequence
    limit = next(a for a in range(1, 100) if st.poisson.sf(a - 1, lam) / st.poisson.sf(0, lam) < 0.05 / (10 + len(errors)))
    ax.axhline(limit, ls="--", color=RED)
    ax.text(2200, limit * 1.15, "too common for an error", color=RED, ha="center", va="bottom")
    ax.text(14, 200, "10 real sequences (ASVs)", color=BLUE)
    ax.text(300, 5.5, "thousands of sequencing errors", color=GREY)
    ax.set_title("Ten species, thousands of different sequences")
    return fig


@figure("topics", "t61_coverage")
def fig_t61_coverage():
    total = np.geomspace(1e5, 1e9, 300)
    fig, ax = plt.subplots(figsize=(8, 3.8))
    for share, col, lab in ((0.1, BLUE, "10%"), (0.01, GREEN, "1%"), (0.001, ORANGE, "0.1%"), (0.0001, RED, "0.01%")):
        ax.plot(total, 1 - np.exp(-total * share * 150 / 4e6), color=col, lw=2)
        half = np.log(2) * 4e6 / 150 / share
        ax.text(half * 0.8, 0.5, lab, color=col, ha="right", fontweight="bold")
    ax.axhline(0.95, ls=":", color="black")
    ax.set(xscale="log", xlabel="reads of 150 bases in the sample", ylabel="share of the genome seen, (61.2)")
    ax.set_title("Species with 10% to 0.01% of the reads, genome of 4 million bases")
    return fig


def main(argv):
    group = argv[1] if len(argv) > 1 else "all"
    only = argv[2] if len(argv) > 2 else None
    done, bad = 0, 0
    for (g, name), fn in REGISTRY.items():
        if group not in ("all", g) or (only and name != only):
            continue
        clash = save(fn(), g, name)
        done += 1
        if clash:
            bad += 1
            print(f"OVERLAP {g}/{name}: " + "; ".join(f"{a!r} x {b!r}" for a, b in clash))
    print(f"figures drawn: {done} -> {os.path.relpath(FIG_DIR, ROOT)}/"
          f"{'' if not bad else f'  ({bad} with overlapping text)'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
