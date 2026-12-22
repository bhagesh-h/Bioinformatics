# Vector and array (code)

**In words.** An ordered list of numbers stored under one name, so you can do
arithmetic on all of them at once. R calls it a *vector* (made with `c()`, for
"combine"); Python uses a NumPy *array*.

**In code.**

| Python | R |
|---|---|
| `import numpy as np`<br>`w = np.array([22.1, 24.8, 23.0])` | `w <- c(22.1, 24.8, 23.0)` |
| `len(w)` gives 3 | `length(w)` gives 3 |
