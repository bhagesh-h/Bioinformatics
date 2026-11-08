"""Small helpers that every Python notebook in this course uses.

A notebook loads this file with `import course` and then calls the helpers by
their full name, so you can always see where a function comes from:

    course.setup("F1_variables_populations_samples")   # make the results folder
    course.show(fig, "population")                     # show a figure and save it
    course.show_table(table)                           # show a table
    course.check(my_answer, 42)                        # check a problem answer
    course.show_equations("0.27", "0.28")              # play equation animations
    course.show_animation("sampling_distribution")     # play a concept animation

Two names are imported on their own, because the problems use them bare:

    from course import ___, exercise

    ___          a blank for you to fill in (three underscores)
    exercise()   wraps a problem: if a ___ is still there you get a short
                 reminder instead of an error that stops the notebook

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


ANIMATIONS = ROOT / "animations" / "rendered"


def _animation_path(name):
    """animations/rendered/<name>.mp4 for a concept animation, or
    animations/rendered/equations/eq_<n>.mp4 for an equation number."""
    name = str(name)
    if name[0].isdigit():
        return ANIMATIONS / "equations" / ("eq_" + name.replace(".", "_") + ".mp4")
    return ANIMATIONS / f"{name}.mp4"


def show_animation(name, caption=None, width=640):
    """Play one course animation under the cell (in a notebook); in a script,
    print where the video is.

    name     a concept animation, "sampling_distribution", or the number of an
             equation in stats.md, "0.28" (its walkthrough video)
    caption  a line under the video (default: the equation number)

    The videos are made by tools/build_animations.sh and stay in
    animations/rendered/, so you can reuse them anywhere. The notebook links
    to them (it does not copy them): open the notebook from inside the course
    folder and they play in place.
    """
    path = _animation_path(name)
    shown = path.relative_to(ROOT).as_posix()
    if not path.exists():
        print(f"  [animation not made yet: {shown} (run tools/build_animations.sh)]")
        return
    if not IN_NOTEBOOK:
        print(f"  [animation: {shown}]")
        return
    from IPython.display import HTML, display
    if caption is None:
        caption = f"Eq. ({name})" if str(name)[0].isdigit() else ""
    # Notebooks live in statsPy/notebooks/<track>/, three folders below the course root.
    display(HTML(f'<figure style="margin:0.6em 0"><video src="../../../{shown}" width="{width}" '
                 f'controls muted playsinline preload="metadata"></video>'
                 f'<figcaption style="font-size:90%;color:#555">{caption}</figcaption></figure>'))


def show_equations(*numbers):
    """Play the walkthrough video of each numbered equation, in order."""
    for number in numbers:
        show_animation(number)


def show_table(table, digits=3):
    """Show a pandas table with numbers rounded to `digits` decimals."""
    rounded = table.round(digits) if hasattr(table, "round") else table
    if IN_NOTEBOOK:
        from IPython.display import display
        display(rounded)
    else:
        with pd.option_context("display.width", 120, "display.max_columns", 20):
            print(rounded.to_string() if hasattr(rounded, "to_string") else rounded)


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


# TRANSITION: names the not-yet-rewritten modules still take from
# `from course import *`. Remove once every module imports explicitly.
import scipy.stats as st  # noqa: E402
COLORS = dict(blue="#2166ac", red="#b2182b", orange="#e08214", green="#1b7837",
              purple="#762a83", grey="#636363")
__all__ = ["np", "pd", "plt", "st", "setup", "show", "show_table", "___",
           "exercise", "check", "BlankNotFilled", "IN_NOTEBOOK", "ROOT", "OUT",
           "COLORS"]
