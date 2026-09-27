"""Helpers shared by every Python module and notebook in this course.

Each module starts with the same three lines:

    import sys, pathlib
    ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
                if (p / "stats.md").exists())
    sys.path.insert(0, str(ROOT / "statsPy")); from course import *

The first two lines find the top folder of the repository (the one that holds
stats.md) from wherever the file is run; the third makes this file importable
and loads the names listed in __all__ below.

What you get
------------
setup(name)          create results/python/<name>/ and remember it; returns the path
show(fig, name)      in a notebook: draw the figure right there, below the cell.
                     Always: save a copy to results/python/<name>/<figure name>.png
show_table(df)       a table: rendered in a notebook, printed as text otherwise
___                  a blank for you to fill in (three underscores)
exercise()           wraps a problem cell so an unfilled blank prints a hint
                     instead of stopping the whole notebook
check(got, want)     compares your answer with the expected value
np, pd, plt, st      numpy, pandas, matplotlib.pyplot, scipy.stats
COLORS               the course palette: blue data, red truth, grey background

Plots, tables and blanks behave the same whether the file is run as a script
(python F1_....py) or as a notebook; only the place the figure appears differs.
"""
import os
import pathlib

import numpy as np
import pandas as pd
import matplotlib

__all__ = ["np", "pd", "plt", "st", "setup", "show", "show_table", "___",
           "exercise", "check", "BlankNotFilled", "IN_NOTEBOOK", "ROOT", "OUT",
           "COLORS"]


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
import scipy.stats as st                      # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = None

# One palette for the whole course, so a colour means the same thing everywhere:
# blue = data / estimate, red = truth or the thing to notice, grey = background.
COLORS = dict(blue="#2166ac", red="#b2182b", orange="#e08214", green="#1b7837",
              purple="#762a83", grey="#636363")
plt.rcParams.update({
    "figure.figsize": (7.5, 3.8), "figure.dpi": 100, "savefig.dpi": 110,
    "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "legend.frameon": False,
})


def setup(name):
    """Make results/python/<name>/ (under $STATS_OUT instead of results/ if that
    variable is set) and return the folder. Call once, at the top of a module."""
    global OUT
    base = pathlib.Path(os.environ.get("STATS_OUT", ROOT / "results"))
    OUT = base / "python" / name
    OUT.mkdir(parents=True, exist_ok=True)
    return OUT


def _label_overlaps(fig, min_px=1):
    """Pairs of text items (titles, axis and tick labels, annotations, legends)
    whose boxes overlap: used by the quality check STATS_CHECK_OVERLAP=1."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); boxes = []
    for t in fig.texts:
        if t.get_visible() and t.get_text().strip():
            boxes.append((t.get_text(), t.get_window_extent(r)))
    for ax in fig.axes:
        texts = [ax.title, ax._left_title, ax._right_title] + list(ax.texts)
        if ax.axison:
            texts += [ax.xaxis.label, ax.yaxis.label]
            for axis in (ax.xaxis, ax.yaxis):
                if not axis.get_visible():
                    continue
                for tick in axis._update_ticks():
                    texts += [lab for lab in (tick.label1, tick.label2) if lab.get_visible()]
        boxes += [(t.get_text(), t.get_window_extent(r)) for t in texts if t.get_visible() and t.get_text().strip()]
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            boxes.append(("<legend>", leg.get_window_extent(r)))
    found = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if min(a.x1, b.x1) - max(a.x0, b.x0) > min_px and min(a.y1, b.y1) - max(a.y0, b.y0) > min_px:
                found.append((boxes[i][0][:30], boxes[j][0][:30]))
    return found


def show(fig, name):
    """Display a figure (notebook) and save it as results/python/<module>/<name>.png."""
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


def show_table(df, digits=3):
    """Show a pandas table: formatted in a notebook, plain text in a script."""
    if IN_NOTEBOOK:
        from IPython.display import display
        display(df.round(digits) if hasattr(df, "round") else df)
    else:
        with pd.option_context("display.width", 120, "display.max_columns", 20):
            print(df.round(digits).to_string() if hasattr(df, "round") else df)


# --------------------------------------------------------------------------
# Fill-in-the-blank machinery
# --------------------------------------------------------------------------
class BlankNotFilled(Exception):
    """Raised when a ___ placeholder is used before it has been filled in."""


class _Blank:
    """The object called ___ . Any use of it (maths, calling, indexing,
    printing, comparing) raises BlankNotFilled, which exercise() catches."""

    def _stop(self, *args, **kwargs):
        raise BlankNotFilled

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        raise BlankNotFilled

    __call__ = __getitem__ = __iter__ = __len__ = _stop
    __add__ = __radd__ = __sub__ = __rsub__ = __mul__ = __rmul__ = _stop
    __truediv__ = __rtruediv__ = __floordiv__ = __pow__ = __rpow__ = _stop
    __neg__ = __abs__ = __lt__ = __le__ = __gt__ = __ge__ = __eq__ = __ne__ = _stop
    __hash__ = object.__hash__          # still usable as a dict key or in a set
    __bool__ = __index__ = __int__ = __float__ = __array__ = _stop
    __format__ = __str__ = _stop

    def __repr__(self):
        return "___"


___ = _Blank()


class exercise:
    """Use as `with exercise():` around a problem. If a ___ is still there, you
    get a one-line reminder and the rest of the notebook keeps running."""

    def __enter__(self):
        return self

    def __exit__(self, kind, err, tb):
        if kind is not None and issubclass(kind, BlankNotFilled):
            print("  Not yet: replace every ___ in this cell, then run it again.")
            return True
        return False


def _has_blank(x):
    if x is ___:
        return True
    if isinstance(x, (list, tuple)):
        return any(_has_blank(v) for v in x)
    return False


def check(got, want, tol=1e-6, what="your answer"):
    """Print whether `got` matches `want` (numbers within tol, else equality)."""
    if _has_blank(got):
        raise BlankNotFilled
    try:
        ok = np.allclose(got, want, atol=tol, rtol=0)
    except TypeError:
        ok = got == want
    if ok:
        print(f"  Correct: {what} = {got}")
    else:
        print(f"  Not quite: {what} = {got}, expected {want}")
    return ok
