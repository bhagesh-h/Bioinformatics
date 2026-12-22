# How a module is laid out

Every module follows the same plan, so you always know where you are:

1. **Header**: the matching topic and equations, the modules it assumes,
   its step in the reading order, and the next module.
2. **Where we are**: how this module follows from the earlier ones.
3. **What you will learn**: the statistics and the code ideas, side by side.
4. **Setup**: the packages, each imported once with a comment saying what it
   is for. Every call names its package (`np.mean`, `stats::sd`).
5. **Numbered sections**: an explanation with the equation and every symbol
   defined, a function built for the job (often saved into the
   [course library](course-library.md)), a call to it, a figure, and a
   "What you see" paragraph. Worked examples sit inside the section they
   belong to.
6. **What to take away**: the main points in a short list.

The scripts use [jupytext](https://jupytext.readthedocs.io) percent format in
Python (`# %%` cells) and `knitr::spin` format in R (`#'` text, `#+` chunks).
Edit the scripts, never the notebooks: the notebooks are regenerated.
