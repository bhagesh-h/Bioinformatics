"""Small helpers that every Python notebook in this course uses.

A notebook loads this file with `import course` and then calls the helpers by
their full name, so you can always see where a function comes from:

    course.setup("F1_variables_populations_samples")   # make the results folder
    course.show(fig, "population")                     # show a figure and save it
    course.show_table(table)                           # show a table
    course.check(by_hand, from_library)               # do two results agree?

Everything else (numpy, pandas, matplotlib, scipy) each notebook imports
itself, at the top, so every package call is written with its package name:
np.mean(...), pd.DataFrame(...), plt.subplots(...), stats.norm.cdf(...).

The functions the course builds and reuses (sampling, plots, tests, models)
are not here: they live in the course library, statsPy/biostat/, and are
loaded with `from biostat import plots` and so on (see Foundations 4).
"""
import os
import pathlib

import numpy as np
import pandas as pd
import matplotlib


def _in_notebook():
    """True when running inside a Jupyter kernel (so figures can be shown)."""
    try:
        from IPython import get_ipython
        ip = get_ipython()
        return ip is not None and "IPKernelApp" in ip.config
    except Exception:
        return False


IN_NOTEBOOK = _in_notebook()
if IN_NOTEBOOK:
    # The Docker image sets MPLBACKEND=Agg for scripts; a notebook needs the
    # inline backend instead, or figures are drawn and never displayed.
    from IPython import get_ipython
    get_ipython().run_line_magic("matplotlib", "inline")
else:
    matplotlib.use("Agg")                      # scripts: draw to files only

import matplotlib.pyplot as plt               # noqa: E402  (after the backend)

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = None

# One look for every figure in the course.
plt.rcParams.update({
    "figure.figsize": (7.5, 3.8), "figure.dpi": 100, "savefig.dpi": 110,
    "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "legend.frameon": False,
})


def setup(name):
    """Make the folder results/python/<name>/ for this notebook's figures.

    If the environment variable STATS_OUT is set, the folder is made under it
    instead of under results/. Returns the folder.
    """
    global OUT
    base = pathlib.Path(os.environ.get("STATS_OUT", ROOT / "results"))
    OUT = base / "python" / name
    OUT.mkdir(parents=True, exist_ok=True)
    return OUT


def _label_overlaps(fig, min_px=1):
    """Pairs of text items (titles, axis and tick labels, annotations, legends)
    whose boxes overlap: used by the quality check STATS_CHECK_OVERLAP=1."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for t in fig.texts:
        if t.get_visible() and t.get_text().strip():
            boxes.append((t.get_text(), t.get_window_extent(renderer)))
    for ax in fig.axes:
        texts = [ax.title, ax._left_title, ax._right_title] + list(ax.texts)
        if ax.axison:
            texts += [ax.xaxis.label, ax.yaxis.label]
            for axis in (ax.xaxis, ax.yaxis):
                if not axis.get_visible():
                    continue
                for tick in axis._update_ticks():
                    texts += [lab for lab in (tick.label1, tick.label2) if lab.get_visible()]
        boxes += [(t.get_text(), t.get_window_extent(renderer))
                  for t in texts if t.get_visible() and t.get_text().strip()]
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            boxes.append(("<legend>", leg.get_window_extent(renderer)))
    found = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if (min(a.x1, b.x1) - max(a.x0, b.x0) > min_px
                    and min(a.y1, b.y1) - max(a.y0, b.y0) > min_px):
                found.append((boxes[i][0][:30], boxes[j][0][:30]))
    return found


def show(fig, name):
    """Show a figure under the cell (in a notebook) and save it as a PNG file.

    fig   a matplotlib figure, for example from plt.subplots()
    name  the file name, without .png; the file goes to the results folder
    """
    path = (OUT or ROOT / "results") / f"{name}.png"
    fig.tight_layout()
    if os.environ.get("STATS_CHECK_OVERLAP"):
        for a, b in _label_overlaps(fig):
            print(f"  [label overlap in {name}: {a!r} / {b!r}]")
    fig.savefig(path, bbox_inches="tight")
    if IN_NOTEBOOK:
        from IPython.display import display
        display(fig)
    else:
        try:
            shown = path.relative_to(ROOT)
        except ValueError:
            shown = path
        print(f"  [figure saved: {shown}]")
    plt.close(fig)


def show_table(table, digits=3):
    """Show a pandas table with numbers rounded to `digits` decimals."""
    rounded = table.round(digits) if hasattr(table, "round") else table
    if IN_NOTEBOOK:
        from IPython.display import display
        display(rounded)
    else:
        with pd.option_context("display.width", 120, "display.max_columns", 20):
            print(rounded.to_string() if hasattr(rounded, "to_string") else rounded)


def check(got, want, tol=1e-6, what="the result"):
    """Print whether `got` agrees with `want` (numbers within tol, else
    equality). Used to confirm that a value computed by hand matches the
    library or a known answer."""
    try:
        ok = np.allclose(got, want, atol=tol, rtol=0)
    except TypeError:
        ok = got == want
    if ok:
        print(f"  Agrees: {what} = {got}")
    else:
        print(f"  Differs: {what} = {got}, expected {want}")
    return ok


# TRANSITION: names the not-yet-rewritten modules still take from
# `from course import *`. Remove once every module imports explicitly.
import scipy.stats as st  # noqa: E402
COLORS = dict(blue="#2166ac", red="#b2182b", orange="#e08214", green="#1b7837",
              purple="#762a83", grey="#636363")
__all__ = ["np", "pd", "plt", "st", "setup", "show", "show_table", "check",
           "IN_NOTEBOOK", "ROOT", "OUT", "COLORS"]
