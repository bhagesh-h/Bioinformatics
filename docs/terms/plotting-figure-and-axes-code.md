# Plotting: figure and axes (code)

**In words.** A *figure* is the whole picture; an *axes* is one panel inside
it with its own x and y axes. A figure can hold several panels side by side.

**In code.**

| Python (matplotlib) | R (base graphics) |
|---|---|
| `fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))` makes 1 row of 2 panels | `par(mfrow = c(1, 2))` makes 1 row of 2 panels |
| `ax[0].hist(x, bins=30)` draws in the first panel | `hist(x, breaks = 30)` draws in the next panel |
| `ax[0].axvline(5)` adds a vertical line | `abline(v = 5)` |
| `ax[0].set_xlabel("weight (g)")` | `xlab = "weight (g)"` inside the plotting call |
